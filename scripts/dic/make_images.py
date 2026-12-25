"""The stereo images of simulated tests, and optionally their DIC fields, from one settings
file. It needs no CalculiX: each test has an FE model file of `fe_model.py`.

    uv run --project scripts/dic scripts/dic/make_images.py \
        scripts/dic/images_example.toml --output data/made_images --dic

For each test `<name>` of the settings, in `<output>/<name>/`, which must not exist yet:

- `images/`: what the cameras record, with noise and vibration, 8-bit PNG:
  `cam<camera>_<step>` (step 00 before loading), `target<camera>_<pose>` of the
  calibration plate and, with `unloaded`, `unloaded<camera>_<number>`;
- `rendered/`: the output of `stereo_images.py`, without noise, with the exact
  displacements and calibration. It is large and may be deleted afterwards;
- with `--dic`, `fields/`: X.csv, Y.csv, Ux/, Uy/, Uz/ and FGlob.csv of
  `stereo_correlate.py`, which the Rust command line reads, and `fields_unloaded/`.

`images_example.toml` explains the settings. A setting which is left out takes the
default of `stereo_images.py` or `stereo_correlate.py`.

Noise seeds: a test takes `noise_seed` of its own table, or else `seed` of [noise]. Tests
with the same seed get the same noise, so give each its own. `--noise-seed N` replaces
`seed` of [noise], and a `noise_seed` of a test moves by as much: it becomes
noise_seed + N - seed. So tests with different seeds keep different seeds, and a test has
the same noise whether it is made alone or with others.
"""

import argparse
import subprocess
import sys
import tempfile
import time
import tomllib
from dataclasses import fields
from pathlib import Path

from camera import Recording
from look import Look

HERE = Path(__file__).resolve().parent

# Names in the settings file. Those which are not renamed below are options of the
# scripts, with - for _.
IMAGES = (
    "roi",
    "scale",
    "margin",
    "step",
    "camera",
    "centre",
    "angle",
    "shift",
    "tilt",
    "poses",
    "target",
    "pattern_seed",
    "samples",
    "background",
    "threads",
)
LOOK = ("preset", *(field.name for field in fields(Look)))
NOISE = ("a", "b", "seed", "vibration", "unloaded")
DIC = (
    "calibration",
    "subset",
    "max_displacement",
    "leave_out",
    "keep_tilt",
    "threads",
)


def check(table: dict, known: tuple[str, ...], where: str) -> None:
    unknown = sorted(set(table) - set(known))
    if unknown:
        raise SystemExit(f"{where}: unknown {', '.join(unknown)}; known: {known}")


def read_settings(path: Path) -> dict:
    """The tables `look`, `noise`, `dic` and `tests`, and `seeds` of the noise by test.
    Each test has its `model`, resolved from the folder of the settings file, and the
    values of `[images]` with its own."""
    settings = tomllib.loads(path.read_text())
    check(settings, ("images", "look", "noise", "dic", "tests"), str(path))
    shared = settings.get("images", {})
    check(shared, IMAGES, "[images]")
    look, noise, dic = (settings.get(n, {}) for n in ("look", "noise", "dic"))
    check(look, LOOK, "[look]")
    check(noise, NOISE, "[noise]")
    check(dic, DIC, "[dic]")
    if look.get("preset", "ideal") not in ("ideal", "realistic"):
        raise SystemExit('[look]: preset is "ideal" or "realistic"')
    if missing := [n for n in ("a", "b", "seed") if n not in noise]:
        raise SystemExit(f"[noise] lacks {', '.join(missing)}")
    if not settings.get("tests"):
        raise SystemExit(f"{path}: no [tests.<name>]")
    tests, seeds = {}, {}
    for name, own in settings["tests"].items():
        check(own, ("model", "noise_seed", *IMAGES), f"[tests.{name}]")
        test = shared | own
        seeds[name] = test.pop("noise_seed", noise["seed"])
        if missing := [n for n in ("model", "roi") if n not in test]:
            raise SystemExit(f"[tests.{name}] lacks {', '.join(missing)}")
        test["model"] = (path.parent / test["model"]).resolve()
        tests[name] = test
    return {"look": look, "noise": noise, "dic": dic, "tests": tests, "seeds": seeds}


def noise_seeds(settings: dict, names: list[str], chosen: int | None) -> dict[str, int]:
    """Of the named tests, with `chosen` of --noise-seed in place of `seed` of [noise].
    The others move by as much, so the choice of `names` does not matter and different
    seeds stay different."""
    base = settings["noise"]["seed"]
    shift = 0 if chosen is None else chosen - base
    seeds = {name: settings["seeds"][name] + shift for name in names}
    if negative := [n for n, seed in seeds.items() if seed < 0]:
        raise SystemExit(f"negative noise seed for {', '.join(negative)}")
    return seeds


def options(table: dict) -> list[str]:
    out = []
    for name, value in table.items():
        flag = "--" + name.replace("_", "-")
        if value is True:
            out.append(flag)
        elif value is not False:
            many = value if isinstance(value, list) else [value]
            out += [flag, *map(str, many)]
    return out


def image_options(test: dict, look: dict) -> list[str]:
    """Of `stereo_images.py`."""
    renamed = {"model": "calculix", "pattern_seed": "seed"}
    table = {renamed.get(k, k): v for k, v in test.items()}
    table["realistic"] = look.get("preset") == "realistic"
    table |= {k: v for k, v in look.items() if k != "preset"}
    return options(table)


def run(script: str, arguments: list[str]) -> None:
    """In an empty folder, because pyvale leaves a log where it runs."""
    with tempfile.TemporaryDirectory() as empty:
        command = [sys.executable, str(HERE / script), *arguments]
        if subprocess.run(command, cwd=empty).returncode:
            raise SystemExit(f"{script} failed")


def make(
    test: dict,
    seed: int,
    settings: dict,
    folder: Path,
    steps: list[int] | None,
    dic: bool,
) -> None:
    noise = settings["noise"]
    camera = noise["a"], noise["b"], seed
    vibration, unloaded = noise.get("vibration", 0.0), noise.get("unloaded", 0)
    rendered = folder / "rendered"
    kept = ["--steps", *map(str, steps)] if steps else []
    start = time.monotonic()
    drawn = [*image_options(test, settings["look"]), "--output", str(rendered), *kept]
    run("stereo_images.py", drawn)
    print(f"rendered in {time.monotonic() - start:.0f} s", flush=True)
    start = time.monotonic()
    Recording(rendered, camera, vibration).write(folder / "images", unloaded)
    print(f"PNG images in {time.monotonic() - start:.0f} s", flush=True)
    if not dic:
        return
    start = time.monotonic()
    measured = ["--images", str(rendered), "--output", str(folder / "fields")]
    measured += ["--noise", *map(str, camera), "--vibration", str(vibration)]
    if unloaded:
        measured += ["--unloaded", str(unloaded), str(folder / "fields_unloaded")]
    run("stereo_correlate.py", measured + options(settings["dic"]))
    print(f"DIC in {time.monotonic() - start:.0f} s", flush=True)


def main(arguments: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("settings", type=Path, help="TOML file")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--noise-seed",
        type=int,
        metavar="N",
        help="instead of seed of [noise]; a test with a noise_seed of its own gets "
        "noise_seed + N - seed",
    )
    parser.add_argument(
        "--pattern-seed",
        type=int,
        help="of speckles and poses, the same for every test, also one with its own",
    )
    parser.add_argument("--tests", nargs="+", metavar="NAME", help="[default: all]")
    parser.add_argument(
        "--steps",
        type=int,
        nargs="+",
        help="load steps to keep, from 0, for a quick try; their noise is not that of "
        "the same steps in a full run",
    )
    parser.add_argument("--dic", action="store_true", help="also measure the fields")
    args = parser.parse_args(arguments)
    settings = read_settings(args.settings.resolve())
    names = args.tests or list(settings["tests"])
    if unknown := [n for n in names if n not in settings["tests"]]:
        have = ", ".join(settings["tests"])
        raise SystemExit(f"no test {', '.join(unknown)}; the settings have {have}")
    seeds = noise_seeds(settings, names, args.noise_seed)
    if len(set(seeds.values())) < len(seeds):
        listed = ", ".join(f"{n}: {seed}" for n, seed in seeds.items())
        print(f"warning: tests share a noise seed, so their noise is equal ({listed})")
    # Before any work, which takes minutes per test.
    for name in names:
        folder = args.output / name
        if folder.exists() and any(folder.iterdir()):
            raise SystemExit(f"{folder} is not empty; choose another --output")
        model = settings["tests"][name]["model"]
        if not model.exists():
            raise SystemExit(f"[tests.{name}]: no FE model file {model}")
    for name in names:
        test = settings["tests"][name]
        if args.pattern_seed is not None:
            test["pattern_seed"] = args.pattern_seed
        print(f"--- {name}, noise seed {seeds[name]}", flush=True)
        folder = (args.output / name).resolve()
        make(test, seeds[name], settings, folder, args.steps, args.dic)


if __name__ == "__main__":
    main()
