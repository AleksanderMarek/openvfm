"""One virtual test through the whole chain, for docs/demonstrator.md: FE model, images,
stereo DIC, strain, identification.

    python3 scripts/dataset/download.py --parts von_mises fe_models
    uv run --project scripts/demonstrator scripts/demonstrator/run.py

It starts from the von Mises test of the public dataset, so it needs no CalculiX. The settings
of the images, the noise and the DIC are those of the dataset, all others are in
`settings.toml`. Results go to `data/demonstrator`, and the document with its figures and
numbers to `docs/`.

With `--quick`, `--new-model`, `--set` or `--output` the document goes to `<output>/report/`
instead, so that `docs/` keeps the published run. `--set` changes any setting. A change of the
material or the specimen needs a new FE model, which is then made with CalculiX:

    export CCX=<path to ccx>    # see scripts/fe/README.md
    uv run --project scripts/demonstrator scripts/demonstrator/run.py --set truth.n=0.3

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
# For fe.py, make_images.py and camera.py, and download.py.
sys.path += [str(ROOT / "scripts" / name) for name in ("fe", "dic", "dataset")]

import numpy as np  # noqa: E402
from checks import outline, strip_data  # noqa: E402
from download import FOLDER, SUMS  # noqa: E402
from fe import find_ccx  # noqa: E402
from make_images import image_options, options  # noqa: E402
from report import make_report  # noqa: E402

STAGES = "fe", "images", "dic", "vfm", "report"
# Of the Rust code, which compiles to one program.
BINARY = ROOT / "target/release/vfm"
DATASET = ROOT / "data" / FOLDER
TEST = "von_mises"  # its name in the settings of the dataset
DOWNLOAD = "python3 scripts/dataset/download.py --parts von_mises fe_models"
# Sections of the settings which describe the FE model.
MODEL = "truth", "elastic", "specimen", "fe"


# --- Settings ----------------------------------------------------------------------------


def merge(base: dict, changes: dict) -> dict:
    out = dict(base)
    for name, value in changes.items():
        out[name] = merge(out[name], value) if isinstance(value, dict) else value
    return out


def dataset_settings(path: Path) -> dict:
    """The sections images, look, noise and dic of a settings file of `make_images.py`, for
    the von Mises test. Its noise seed is that of the published fields."""
    found = tomllib.loads(path.read_text())
    test = found["tests"][TEST]
    noise = found["noise"] | {"seed": test["noise_seed"]}
    images = found["images"] | {"pattern_seed": test["pattern_seed"]}
    # Known to make_images.py too, so that --set can name them; its defaults.
    images = {"scale": 0.020225, "target": 1.0} | images
    return {
        "images": images,
        "look": found["look"],
        "noise": noise,
        "dic": found["dic"],
    }


def read_settings(
    quick: bool = False,
    changes: list[str] = (),
    new_model: bool = False,
    source: Path = ROOT / "scripts/dataset/settings.toml",
) -> dict:
    """The settings with those of the dataset, the values of `[quick]` if asked for, then
    `changes` like `truth.n=0.3`. `new_model` tells whether the FE model of the dataset
    does not do."""
    s = dataset_settings(source)
    s |= tomllib.loads((HERE / "settings.toml").read_text())
    smaller = s.pop("quick")
    s["every"], every = 1, smaller.pop("every")
    if quick:
        s = merge(s, smaller)
        s["every"] = every
    for change in changes:
        name, _, text = change.partition("=")
        section, _, key = name.strip().partition(".")
        if not isinstance(s.get(section), dict) or key not in s[section]:
            raise SystemExit(
                f"no setting {name}; see scripts/demonstrator/settings.toml and "
                "scripts/dataset/settings.toml"
            )
        try:
            value = tomllib.loads(f"value = {text}")["value"]
        except tomllib.TOMLDecodeError:
            raise SystemExit(f"cannot read the value of {change}") from None
        old = s[section][key]
        s[section][key] = float(value) if isinstance(old, float) else value
        new_model |= section in MODEL
    s["new_model"] = new_model
    if new_model and s["every"] > 1:
        # The same pulls, since they follow a power of the step.
        s["fe"]["steps"] //= s["every"]
        s["every"] = 1
    return s


# --- Commands ------------------------------------------------------------------------------


@dataclass
class Command:
    name: str  # of its log
    arguments: list
    after: Callable[[], None] = lambda: None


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
        command.after()

    with ThreadPoolExecutor(at_once) as pool:
        list(pool.map(run, commands))


# --- Stages ------------------------------------------------------------------------------


def check_dataset(dataset: Path = DATASET) -> None:
    """The parts which the published run needs."""
    needed = [
        SUMS,
        "settings.toml",
        f"{TEST}/exact/dataset.toml",
        f"{TEST}/noisy/dataset.toml",
        f"fe_models/{TEST}.npz",
    ]
    if missing := [name for name in needed if not (dataset / name).is_file()]:
        raise SystemExit(
            f"the public dataset is not complete in {dataset}: no {', '.join(missing)}\n"
            f"Download it with:\n\n    {DOWNLOAD}\n"
        )


def compare_with_dataset(s: dict, dataset: Path) -> None:
    """The settings describe the FE model of the dataset, so both must say the same."""
    wrong = []

    def same(name: str, ours, theirs) -> None:
        if not np.allclose(ours, theirs, rtol=1e-9):
            wrong.append(f"{name}: {ours} in settings.toml, {theirs} in the dataset")

    test = tomllib.loads((dataset / TEST / "exact/dataset.toml").read_text())
    for name in ("y0", "k", "n"):
        same(name, s["truth"][name], test["truth"][name])
    for name in ("youngs_modulus", "poisson_ratio"):
        same(name, s["elastic"][name], test[name])
    with np.load(dataset / f"fe_models/{TEST}.npz") as model:
        sheet, thickness = json.loads(str(model["sheet"])), float(model["thickness"])
        pull = model["displacements"][:, model["top"], 1]
    specimen = s["specimen"]
    same("thickness", specimen["thickness"], thickness)
    for name in ("width", "height"):
        same(name, specimen[name], sheet[name])
    ours = [[float(v) for v in cut.split(",")] for cut in specimen["cuts"]]
    same(
        "cuts",
        ours,
        [[cut[k] for k in ("x", "y", "rx", "ry")] for cut in sheet["cuts"]],
    )
    part = np.arange(1, s["fe"]["steps"] + 1) / s["fe"]["steps"]
    if len(pull) != len(part):
        wrong.append(f"steps: {len(part)} in settings.toml, {len(pull)} in the dataset")
    elif not np.allclose(
        pull, specimen["pull"] * part[:, None] ** s["fe"]["ramp"], atol=1e-5
    ):
        wrong.append("pull and ramp do not give the displacements in the dataset")
    trim = tomllib.loads((dataset / TEST / "noisy/dataset.toml").read_text())["trim"]
    if int(trim.split(":")[0]) != s["measure"]["outside"]:
        wrong.append(f"outside: the dataset has the trim {trim}")
    if wrong:
        raise SystemExit("\n".join(["settings.toml does not fit the dataset", *wrong]))


def link_steps(source: Path, folder: Path, every: int) -> None:
    """A copy of a data folder by links, with every `every`-th load step up to the last."""
    folder.mkdir(parents=True)

    def link(path: Path, to: Path) -> None:
        to.parent.mkdir(parents=True, exist_ok=True)
        to.symlink_to(os.path.relpath(path.resolve(), to.parent.resolve()))

    for path in sorted(source.rglob("*.csv")):
        name = path.relative_to(source)
        if name == Path("FGlob.csv"):
            force = path.read_text().split()[every - 1 :: every]
            (folder / name).write_text("\n".join(force) + "\n")
        elif path.stem.isdigit():
            step, rest = divmod(int(path.stem) + 1, every)
            if not rest:
                link(path, folder / name.with_name(f"{step - 1}.csv"))
        else:
            link(path, folder / name)


def fe(s: dict, out: Path) -> None:
    """The FE model and its exact fields: from the dataset, or new from CalculiX."""
    folder = out / "fe"
    if s["new_model"]:
        new_model(s, out)
        return
    compare_with_dataset(s, DATASET)
    folder.mkdir(parents=True)
    (folder / "model.npz").symlink_to(DATASET / f"fe_models/{TEST}.npz")
    for name in ("exact", "noisy"):
        link_steps(DATASET / TEST / name, folder / name, s["every"])


def new_model(s: dict, out: Path) -> None:
    """With the options which made the model of the dataset, where they are not changed."""
    find_ccx()
    # The report draws notches at the sides only: find out now.
    outline(s["specimen"]["cuts"], s["specimen"]["width"], np.zeros(1))
    given = {
        "hardening": "ludwik",
        "e": s["elastic"]["youngs_modulus"],
        "nu": s["elastic"]["poisson_ratio"],
        **s["truth"],
        **{k: s["specimen"][k] for k in ("width", "height", "thickness", "pull")},
        **{k.replace("_", "-"): v for k, v in s["fe"].items()},
        "roi": s["images"]["roi"],
        "threads": s["run"]["threads"],
        "output": out / "fe/displacements",
        "exact": out / "fe/exact_whole",
        "work": out / "fe/work",
    }
    arguments = ["--shape=deep-notched-tall", "--clamped", "--exact-areas"]
    arguments += [f"--{name}={value}" for name, value in given.items()]
    arguments += [f"--cut={cut}" for cut in s["specimen"]["cuts"]]
    run_all([Command("fe", script("fe", "specimen.py", *arguments))], out / "logs")
    made = script("dic", "fe_model.py", out / "fe/work", out / "fe/model.npz")
    run_all([Command("fe_model", made)], out / "logs")
    # The height which is identified from, as the exact fields of the dataset have.
    crop(out / "fe/exact_whole", out / "fe/exact", s["measure"]["outside"])


def crop(source: Path, folder: Path, rows: int) -> None:
    """A copy of a data folder without `rows` rows at each loaded end."""
    for path in sorted(source.rglob("*.csv")):
        to = folder / path.relative_to(source)
        to.parent.mkdir(parents=True, exist_ok=True)
        lines = path.read_text().splitlines(keepends=True)
        to.write_text("".join(lines if to.name == "FGlob.csv" else lines[rows:-rows]))


def images(s: dict, out: Path) -> None:
    """Both cameras at every load step, and the calibration plate."""
    test = s["images"] | {"model": out / "fe/model.npz", "threads": s["run"]["threads"]}
    kept = []
    if s["every"] > 1:
        kept = ["--steps", *range(s["every"] - 1, s["fe"]["steps"], s["every"])]
    # As make_images.py does, but only once for all noise seeds.
    arguments = [*image_options(test, s["look"]), "--output", out / "images", *kept]
    run_all(
        [Command("images", script("dic", "stereo_images.py", *arguments))], out / "logs"
    )


def dic(s: dict, out: Path) -> None:
    """Calibration and correlation, without noise and with that of every seed."""
    noise = s["noise"]
    # As make_images.py does.
    common = ["--images", out / "images", *options(s["dic"])]
    commands = [
        Command(
            "dic_clean",
            script(
                "dic", "stereo_correlate.py", *common, "--output", out / "dic/clean"
            ),
        )
    ]
    for seed in s["measure"]["seeds"]:
        arguments = [
            "--output", out / f"dic/noise{seed}",
            "--noise", noise["a"], noise["b"], seed,
            "--vibration", noise["vibration"],
            "--unloaded", s["measure"]["unloaded"], out / f"dic/noise{seed}_unloaded",
        ]  # fmt: skip
        made = script("dic", "stereo_correlate.py", *common, *arguments)
        commands.append(Command(f"dic_noise{seed}", made))
    run_all(commands, out / "logs", s["run"]["at_once"])


def spoil_force(source: Path, folder: Path, factor: float) -> None:
    """A copy of a DIC folder with another force. Everything else stays."""
    folder.mkdir(parents=True)
    for name in ("X.csv", "Y.csv", "Ux", "Uy", "Uz"):
        (folder / name).symlink_to(os.path.relpath(source / name, folder))
    force = (source / "FGlob.csv").read_text().split()
    text = "".join(f"{factor * float(value):.10g}\n" for value in force)
    (folder / "FGlob.csv").write_text(text)


# The fits whose fields the report reads. The others keep only parameters and work.
KEPT = "exact", "displacements", "displacements_narrow", "clean", "cropped"


def vfm(s: dict, out: Path) -> None:
    """Every identification, with the command line."""
    elastic = [
        "--youngs-modulus", s["elastic"]["youngs_modulus"],
        "--poisson-ratio", s["elastic"]["poisson_ratio"],
    ]  # fmt: skip
    rows, columns = grid_shape(out / "images/exact_level/X.csv")
    outside = s["measure"]["outside"]
    trim = ["--trim", f"{outside}:{rows - outside},0:{columns}"]
    thickness = ["--from", "displacements", "--thickness", s["specimen"]["thickness"]]
    # The published fields have no Uz, so no bending is removed from any of these.
    flat = [*thickness, "--bending", "keep"]
    measured = [*elastic, *flat, *trim]
    settings = ["--repeats", 1, "--threads", s["run"]["threads"]]
    fits, commands = out / "vfm", []
    seeds = s["measure"]["seeds"]
    first = out / f"dic/noise{seeds[0]}"

    def identify(name, source, given, *more, law="ludwik", fields=("uniform", "total")):
        for kind in fields:
            folder = fits / name / kind

            def drop(folder=folder, name=name, kind=kind):
                if kind != "total" or name not in (*KEPT, first.name):
                    for part in ("F", "strain", "stress"):
                        shutil.rmtree(folder / part, ignore_errors=True)

            commands.append(
                Command(
                    f"vfm_{name}_{kind}",
                    [BINARY, source, *given, "--hardening", law, "--fields", kind]
                    + [*more, *settings, "--write", folder],
                    drop,
                )
            )

    level = out / "images/exact_level"
    prepared = [*elastic, "--from", "F"]
    identify("exact", out / "fe/exact", prepared)
    if (out / "fe/noisy").exists() and s["every"] == 1:
        # The folder itself: its dataset.toml has the rows to leave out.
        identify("published", DATASET / TEST / "noisy", prepared)
    identify("displacements", level, measured)
    identify("clean", out / "dic/clean", measured)
    for seed in seeds:
        noisy, name = out / f"dic/noise{seed}", f"noise{seed}"
        identify(name, noisy, measured)
        quiet = "--unloaded", out / f"dic/{name}_unloaded"
        identify(f"{name}_unloaded", noisy, measured, *quiet)
        identify(f"{name}_bending", noisy, [*elastic, *thickness, *trim])
    # To find the cause of errors: a narrower strain fit, and no rows beyond the region.
    identify("displacements_narrow", level, measured, "--smoothing", 1)
    identify("noise_narrow", first, measured, "--smoothing", 1)
    crop(level, fits / "input_cropped", outside)
    identify("cropped", fits / "input_cropped", [*elastic, *flat])

    # Wrong inputs.
    factor = s["wrong"]["force_factor"]
    spoilt = fits / "input_force"
    spoil_force(first, spoilt, factor)
    identify("wrong_force", spoilt, measured)
    # The same force with E as much too high: then everything scales exactly.
    stiffer = elastic.copy()
    stiffer[1] = f"{factor * s['elastic']['youngs_modulus']:.10g}"
    identify("wrong_force_and_e", spoilt, [*stiffer, *flat, *trim])
    identify("wrong_small", first, measured, "--formulation", "small")
    identify("wrong_linear", first, measured, law="linear")

    # A plain strip calculated by hand, where every point has the same strain.
    strip_data(s, fits / "input_strip")
    strip = [*elastic, "--from", "F"]
    identify("strip", fits / "input_strip", strip)
    identify("strip_small", fits / "input_strip", strip, "--formulation", "small")
    # How weakly n alone is determined.
    for shift in (-0.06, 0.06):
        n = f"{min(s['truth']['n'] + shift, 1.0):.10g}"
        bounds = ["--lower", f"10,10,{n}", "--upper", f"2000,10000,{n}"]
        name = f"n_{'low' if shift < 0 else 'high'}"
        identify(name, first, measured, *bounds, fields=("uniform",))
    # The time of one identification, without writing files.
    for kind in ("uniform", "total"):
        given = [*measured, "--hardening", "ludwik", "--fields", kind]
        repeated = ["--repeats", 10, "--threads", s["run"]["threads"]]
        commands.append(Command(f"time_{kind}", [BINARY, first, *given, *repeated]))
    run_all(commands, out / "logs")


def grid_shape(path: Path) -> tuple[int, int]:
    lines = path.read_text().splitlines()
    return len(lines), lines[0].count(",") + 1


@dataclass
class Stage:
    run: Callable[[dict, Path], None]
    settings: tuple[str, ...]  # sections of the settings it depends on
    code: tuple[str, ...]  # files, from the root of the repository
    folders: tuple[str, ...]  # what it writes, in the output folder


WORK = {
    "fe": Stage(
        fe,
        (*MODEL, "every", "new_model", "images", "measure", "dataset"),
        tuple(f"scripts/fe/{n}.py" for n in ("specimen", "fe", "mesh", "shapes")),
        ("fe",),
    ),
    "images": Stage(
        images,
        ("images", "look"),
        tuple(
            f"scripts/dic/{n}.py"
            for n in ("stereo_images", "stereo", "images", "render", "look")
        ),
        ("images",),
    ),
    "dic": Stage(
        dic,
        ("noise", "dic", "measure"),
        tuple(
            f"scripts/dic/{n}.py" for n in ("stereo_correlate", "camera", "look", "dic")
        ),
        ("dic",),
    ),
    "vfm": Stage(vfm, ("wrong",), ("scripts/demonstrator/checks.py",), ("vfm",)),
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
        "--new-model",
        action="store_true",
        help="make the FE model with CalculiX instead of taking that of the dataset; a "
        "change of truth, elastic, specimen or fe by --set does this too. Needs CCX",
    )
    parser.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="SECTION.NAME=VALUE",
        help="change a setting of settings.toml or of the dataset; repeat",
    )
    parser.add_argument(
        "--output", type=Path, help="folder [default: data/demonstrator]"
    )
    parser.add_argument(
        "--from", dest="first", choices=STAGES, help="run this and later"
    )
    parser.add_argument("--force", action="store_true", help="run every stage")
    args = parser.parse_args()
    standard = ROOT / "data/demonstrator"
    suffix = (
        "_quick" * args.quick
        + "_new_model" * args.new_model
        + "_changed" * bool(args.set)
    )
    out = (args.output or Path(f"{standard}{suffix}")).resolve()
    published = out == standard and not suffix
    source = DATASET / "settings.toml"
    if not source.is_file():
        source = ROOT / "scripts/dataset/settings.toml"
    s = read_settings(args.quick, args.set, args.new_model, source)
    if s["new_model"]:
        find_ccx()
        s["dataset"] = None
    else:
        check_dataset()
        s["dataset"] = hashlib.sha256((DATASET / SUMS).read_bytes()).hexdigest()
    first = STAGES[0] if args.force else args.first

    start = time.monotonic()
    seconds = run_stages(s, out, first)
    document = make_report(s, out, seconds, published, args.quick)
    print(f"report   {document}")
    print(f"total    {(time.monotonic() - start) / 60:.1f} min")


if __name__ == "__main__":
    main()
