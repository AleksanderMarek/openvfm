"""The virtual experiment of docs/demonstrator.md: FE, images, stereo DIC, identification.

    export CCX=<path to ccx>    # see scripts/fe/README.md
    uv run --project scripts/demonstrator scripts/demonstrator/run.py

Everything it depends on is in `settings.toml`. Results go to `data/demonstrator`, and the
document with its figures and numbers to `docs/`. With `--quick`, `--set` or `--output` the
document goes to `<output>/report/` instead, so that `docs/` keeps the published run.
`--realistic` takes the images of `[realistic]`: output in `data/demonstrator_realistic`, and
its main results for section 10 of the document in `docs/demonstrator/`.

A stage is skipped if its settings, its scripts and the stage before it are unchanged and
its files are as it left them. The stages: fe, images, dic, vfm, report (always runs).
"""

import argparse
import hashlib
import inspect
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
# For fe.py and camera.py.
sys.path += [str(ROOT / "scripts/fe"), str(ROOT / "scripts/dic")]

from checks import strip_check, strip_data  # noqa: E402
from fe import find_ccx  # noqa: E402
from report import make_report, record_realistic, record_repeat  # noqa: E402

STAGES = "fe", "images", "dic", "vfm", "report"
# Of the Rust code, which compiles to one program.
BINARY = ROOT / "target/release/vfm_rust"


# --- Settings ----------------------------------------------------------------------------


def merge(base: dict, changes: dict) -> dict:
    out = dict(base)
    for name, value in changes.items():
        out[name] = merge(out[name], value) if isinstance(value, dict) else value
    return out


def read_settings(
    quick: bool = False, changes: list[str] = (), realistic: bool = False
) -> dict:
    """With the values of `[realistic]` and `[quick]` if asked for, then `changes` like
    `truth.n=0.3`."""
    settings = tomllib.loads((HERE / "settings.toml").read_text())
    smaller, real = settings.pop("quick"), settings.pop("realistic")
    if realistic:
        settings = merge(settings, real)
    if quick:
        settings = merge(settings, smaller)
    for change in changes:
        name, _, text = change.partition("=")
        section, _, key = name.strip().partition(".")
        if key not in settings.get(section, {}):
            raise SystemExit(
                f"no setting {name}; see scripts/demonstrator/settings.toml"
            )
        try:
            value = tomllib.loads(f"value = {text}")["value"]
        except tomllib.TOMLDecodeError:
            raise SystemExit(f"cannot read the value of {change}") from None
        old = settings[section][key]
        settings[section][key] = float(value) if isinstance(old, float) else value
    return settings


# --- Commands ------------------------------------------------------------------------------


@dataclass
class Command:
    name: str  # of its log
    arguments: list


def script(project: str, name: str, *arguments) -> list:
    folder = ROOT / "scripts" / project
    return ["uv", "run", "--quiet", "--project", folder, folder / name, *arguments]


def run_all(commands: list[Command], logs: Path, at_once: int = 1) -> None:
    """In an empty folder, because pyvale leaves a log where it runs."""
    logs.mkdir(parents=True, exist_ok=True)

    def run(command: Command) -> None:
        log = logs / f"{command.name}.log"
        with tempfile.TemporaryDirectory() as empty, open(log, "w") as out:
            arguments = [str(a) for a in command.arguments]
            result = subprocess.run(
                arguments, cwd=empty, stdout=out, stderr=subprocess.STDOUT
            )
        if result.returncode:
            # Without the lines of pyvale, which come after the error.
            lines = [v for v in log.read_text().splitlines() if not v.startswith("[2")]
            end = "\n".join(lines[-15:])
            raise SystemExit(f"{command.name} failed, see {log}\n{end}")

    with ThreadPoolExecutor(at_once) as pool:
        list(pool.map(run, commands))


# --- Stages ------------------------------------------------------------------------------


def fe(s: dict, out: Path) -> None:
    """Displacements, strain and force from CalculiX on two meshes, and a plain strip."""
    truth, specimen, model = s["truth"], s["specimen"], s["fe"]
    find_ccx()

    def specimen_command(name: str, prefix: str, threads: int, *more) -> Command:
        options = {
            "hardening": "ludwik",
            "e": s["elastic"]["youngs_modulus"],
            "nu": s["elastic"]["poisson_ratio"],
            **truth,
            **{k: specimen[k] for k in ("width", "height", "thickness", "roi", "pull")},
            "steps": model["steps"],
            "ramp": model["ramp"],
            "substeps": model["substeps"],
            "size": model[f"{prefix}size"],
            "size-at-cuts": model[f"{prefix}size_at_cuts"],
            "threads": threads,
        }
        listed = [f"--{k}={v}" for k, v in options.items()]
        listed += [f"--cut={cut}" for cut in specimen["cuts"]]
        return Command(f"fe_{name}", script("fe", "specimen.py", *listed, *more))

    threads = max(2, s["run"]["threads"])
    fine = specimen_command(
        "fine",
        "",
        threads - threads // 3,
        "--output", out / "fe/displacements",
        "--exact", out / "fe/exact",
        "--work", out / "fe/work",
    )  # fmt: skip
    coarse = specimen_command(
        "coarse",
        "coarse_",
        threads // 3,
        "--output", out / "fe/coarse",
        "--exact", out / "fe/coarse_exact",
    )  # fmt: skip
    run_all([fine, coarse], out / "logs", 2)
    strip_check(s, out / "fe/strip")


def images(s: dict, out: Path) -> None:
    """Both cameras at every load step, and the calibration plate."""
    pictures = s["images"]
    run_all(
        [
            Command(
                "images",
                script(
                    "dic",
                    "stereo_images.py",
                    "--calculix", out / "fe/work",
                    "--output", out / "images",
                    "--roi", s["specimen"]["roi"],
                    "--thickness", s["specimen"]["thickness"],
                    "--margin", pictures["margin"],
                    "--shift", pictures["shift"],
                    "--tilt", *pictures["tilt"],
                    "--poses", pictures["poses"],
                    "--seed", pictures["seed"],
                    "--threads", s["run"]["threads"],
                    *([f"--{pictures['look']}"] if "look" in pictures else []),
                ),
            )
        ],
        out / "logs",
    )  # fmt: skip


def dic(s: dict, out: Path) -> None:
    """Calibration and correlation, without noise and with that of every seed."""
    noise, at_once = s["noise"], 2
    common = ["--images", out / "images", "--threads", max(1, s["run"]["threads"] // 2)]
    commands = [
        Command(
            "dic_clean",
            script(
                "dic", "stereo_correlate.py", *common, "--output", out / "dic/clean"
            ),
        )
    ]
    for seed in noise["seeds"]:
        folder = out / f"dic/noise{seed}"
        arguments = [
            "--output", folder,
            "--noise", noise["a"], noise["b"], seed,
            "--unloaded", noise["unloaded"], out / f"dic/noise{seed}_unloaded",
        ]  # fmt: skip
        if "vibration" in noise:
            arguments += ["--vibration", noise["vibration"]]
        commands.append(
            Command(
                f"dic_noise{seed}",
                script("dic", "stereo_correlate.py", *common, *arguments),
            )
        )
    run_all(commands, out / "logs", at_once)


def spoil_force(source: Path, folder: Path, factor: float) -> None:
    """A copy of a DIC folder with another force. Everything else must stay: without Uz/
    bending would not be removed, and the copy would differ by more than its force."""
    folder.mkdir(parents=True)
    for name in ("X.csv", "Y.csv", "Ux", "Uy", "Uz"):
        (folder / name).symlink_to(os.path.relpath(source / name, folder))
    force = (source / "FGlob.csv").read_text().split()
    text = "".join(f"{factor * float(value):.10g}\n" for value in force)
    (folder / "FGlob.csv").write_text(text)


def vfm(s: dict, out: Path) -> None:
    """Every identification, with the command line and its defaults."""
    elastic = [
        "--youngs-modulus", s["elastic"]["youngs_modulus"],
        "--poisson-ratio", s["elastic"]["poisson_ratio"],
    ]  # fmt: skip
    measured = [*elastic, "--thickness", s["specimen"]["thickness"]]
    settings = ["--repeats", 1, "--threads", s["run"]["threads"]]
    fits, commands = out / "vfm", []

    def identify(
        name, source, options, *more, law="ludwik", fields=("uniform", "total")
    ):
        for kind in fields:
            commands.append(
                Command(
                    f"vfm_{name}_{kind}",
                    [BINARY, source, *options, "--hardening", law, "--fields", kind]
                    + [*more, *settings, "--write", fits / name / kind],
                )
            )

    displacements = out / "fe/displacements"
    identify("exact", out / "fe/exact", elastic)
    identify("displacements", displacements, measured)
    identify("moved", out / "images/exact_level", measured)
    identify("clean", out / "dic/clean", measured)
    for seed in s["noise"]["seeds"]:
        noisy = out / f"dic/noise{seed}"
        identify(f"noise{seed}", noisy, measured)
        identify(
            f"noise{seed}_unloaded",
            noisy,
            measured,
            "--unloaded",
            out / f"dic/noise{seed}_unloaded",
        )
    # Not judged: a narrower fit from displacements to strain, to find the cause of errors.
    identify("displacements_narrow", displacements, measured, "--smoothing", 1)

    first = out / f"dic/noise{s['noise']['seeds'][0]}"
    identify("noise_narrow", first, measured, "--smoothing", 1)
    # The width which the program itself suggests for the noise of the published run.
    identify("noise_suggested", first, measured, "--smoothing", 2)
    spoilt = fits / "input_force"
    spoil_force(first, spoilt, s["predictions"]["force_factor"])
    identify("wrong_force", spoilt, measured)
    identify("wrong_small", first, measured, "--formulation", "small")
    identify("wrong_linear", first, measured, law="linear")
    # The same force with E as much too high: then everything scales exactly.
    factor = s["predictions"]["force_factor"]
    stiffer = ["--youngs-modulus", f"{factor * s['elastic']['youngs_modulus']:.10g}"]
    identify("wrong_force_and_e", spoilt, [*measured[2:], *stiffer])
    # A plain strip calculated by hand, where every point has the same strain.
    strip_data(s, fits / "input_strip")
    identify("strip", fits / "input_strip", elastic)
    identify("strip_small", fits / "input_strip", elastic, "--formulation", "small")
    # How weakly n alone is determined.
    for shift in (-0.06, 0.06):
        n = f"{min(s['truth']['n'] + shift, 1.0):.10g}"
        bounds = ["--lower", f"10,10,{n}", "--upper", f"2000,10000,{n}"]
        name = f"n_{'low' if shift < 0 else 'high'}"
        identify(name, first, measured, *bounds)
    run_all(commands, out / "logs")


@dataclass
class Stage:
    run: Callable[[dict, Path], None]
    settings: tuple[str, ...]  # sections of the settings it depends on
    code: tuple[str, ...]  # files, from the root of the repository
    folders: tuple[str, ...]  # what it writes, in the output folder


WORK = {
    "fe": Stage(
        fe,
        ("truth", "elastic", "specimen", "fe"),
        (
            "scripts/demonstrator/checks.py",
            *(f"scripts/fe/{n}.py" for n in ("specimen", "fe", "mesh")),
        ),
        ("fe",),
    ),
    "images": Stage(
        images,
        ("images",),
        tuple(
            f"scripts/dic/{n}.py"
            for n in (
                "stereo_images",
                "stereo",
                "images",
                "render",
                "look",
                "fe_displacements",
            )
        ),
        ("images",),
    ),
    "dic": Stage(
        dic,
        ("noise",),
        tuple(
            f"scripts/dic/{n}.py" for n in ("stereo_correlate", "camera", "look", "dic")
        ),
        ("dic",),
    ),
    "vfm": Stage(vfm, ("predictions",), (), ("vfm",)),
}


# --- Which stages to run -----------------------------------------------------------------


def key_of(name: str, stage: Stage, s: dict, before: str) -> str:
    """Changes if anything does which the stage depends on. The number of threads is left
    out: it is not meant to change results."""
    parts = [before, json.dumps({k: s[k] for k in stage.settings}, sort_keys=True)]
    code = [ROOT / file for file in stage.code]
    if name == "vfm":
        code.append(BINARY)
    parts.append(inspect.getsource(stage.run))
    parts += [hashlib.sha256(file.read_bytes()).hexdigest() for file in code]
    return hashlib.sha256("\n".join(parts).encode()).hexdigest()


def files_of(stage: Stage, out: Path) -> str:
    """Names, sizes and times of the files of a stage."""
    found = hashlib.sha256()
    for folder in stage.folders:
        for path in sorted((out / folder).rglob("*")):
            status = path.lstat()
            if not path.is_dir():
                found.update(f"{path} {status.st_size} {status.st_mtime_ns}\n".encode())
    return found.hexdigest()


def run_stages(s: dict, out: Path, first: str | None) -> dict[str, float]:
    """Seconds of each stage, those of the last run if it is skipped."""
    subprocess.run(["cargo", "build", "--release", "--quiet"], cwd=ROOT, check=True)
    stamps = out / "stamps"
    stamps.mkdir(parents=True, exist_ok=True)
    forced, before, seconds = False, "", {}
    for name, stage in WORK.items():
        forced |= name == first
        stamp = stamps / f"{name}.json"
        before = key_of(name, stage, s, before)
        old = json.loads(stamp.read_text()) if stamp.exists() else {}
        same = old.get("key") == before and old.get("files") == files_of(stage, out)
        if same and not forced:
            seconds[name] = old["seconds"]
            print(
                f"{name:<8} unchanged, took {old['seconds']:.0f} s before", flush=True
            )
            continue
        print(f"{name:<8} {stage.run.__doc__.splitlines()[0]}", flush=True)
        stamp.unlink(missing_ok=True)
        for folder in stage.folders:
            shutil.rmtree(out / folder, ignore_errors=True)
        start = time.monotonic()
        stage.run(s, out)
        seconds[name] = time.monotonic() - start
        print(f"{'':<8} {seconds[name]:.0f} s", flush=True)
        record = {
            "key": before,
            "files": files_of(stage, out),
            "seconds": seconds[name],
        }
        stamp.write_text(json.dumps(record, indent=1) + "\n")
    return seconds


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--quick", action="store_true", help="a smaller run of the whole chain"
    )
    parser.add_argument(
        "--realistic", action="store_true", help="images like those of a real test"
    )
    parser.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="SECTION.NAME=VALUE",
        help="change a setting, as in settings.toml; repeat",
    )
    parser.add_argument(
        "--output", type=Path, help="folder [default: data/demonstrator]"
    )
    parser.add_argument(
        "--from", dest="first", choices=STAGES, help="run this and later"
    )
    parser.add_argument("--force", action="store_true", help="run every stage")
    parser.add_argument(
        "--repeat",
        action="store_true",
        help="run everything again in data/demonstrator_repeat and record how far the "
        "results are from the published ones",
    )
    args = parser.parse_args()
    if args.repeat and (args.quick or args.realistic or args.set or args.output):
        parser.error("--repeat repeats the published run, without other options")
    standard = ROOT / "data/demonstrator"
    suffix = (
        "_repeat" * args.repeat
        + "_realistic" * args.realistic
        + "_quick" * args.quick
        + "_changed" * bool(args.set)
    )
    out = (args.output or Path(f"{standard}{suffix}")).resolve()
    whole = out == Path(f"{standard}{suffix}") and not (args.quick or args.set)
    published = whole and not (args.realistic or args.repeat)
    s = read_settings(args.quick, args.set, args.realistic)
    first = STAGES[0] if args.force or args.repeat else args.first

    start = time.monotonic()
    seconds = run_stages(s, out, first)
    results = make_report(s, out, seconds, published, args.quick)
    print(f"report   {results['document']}")
    print(f"total    {(time.monotonic() - start) / 60:.1f} min")
    if args.realistic and whole:
        record_realistic(results, out, standard)
        print("run without --realistic to put the results into the document")
    if args.repeat:
        record_repeat(s, results)
        if (standard / "stamps/vfm.json").exists():
            print("run without --repeat to put the comparison into the document")


if __name__ == "__main__":
    main()
