"""The public dataset (issue 66), from solved CalculiX models to its folders.

    uv run --project scripts/dic scripts/dataset/make_dataset.py \\
        --fe <folder> --work <new folder> --output <new folder>

`--fe` holds the FE models: `von_mises/` with `work/`, `displacements/` and `exact/`, the
folders which `scripts/fe/specimen.py` writes for `--work`, `--output` and `--exact`; and
`yld2000/work/<pull>/` of `scripts/fe/hill_dn.sh`. `dataset.md` has the commands. `--work`
keeps images and logs, about 10 GB. Commit first: the commit goes into the README of the
dataset.
"""

import argparse
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOLVER = ROOT / "target/release/vfm_rust"
# Working folder of CalculiX, in the folder of --fe.
MODELS = {
    "von_mises": "von_mises/work",
    "yld2000_30": "yld2000/work/30",
    "yld2000_45": "yld2000/work/45",
    "yld2000_60": "yld2000/work/60",
}
# Rows at each loaded end which are measured but not identified from: as many as the strain
# fit reaches, 3 x 2.65 points, so that the strain of all others has data on both sides.
OUTSIDE = 8
# Significant digits in the CSV files. Fits with 7 agree with those of all 17, and the
# dataset is less than half as large; with 6, fits of exact data begin to change.
DIGITS = 7
TESTS = {
    "von_mises": "von_mises/noisy",
    "yld2000_30": "yld2000/30",
    "yld2000_45": "yld2000/45",
    "yld2000_60": "yld2000/60",
}
MATERIAL = (
    "youngs_modulus = 200_000   # MPa\npoisson_ratio = 0.3\nthickness = 1.5   # mm\n"
)
SOURCE = 'data = "F"   # --from displacements starts from Ux and Uy instead\n'
TRUTH = 'truth = { hardening = "ludwik", y0 = 174, k = 504, n = 0.51 }   # MPa\n'


def run(log: Path, *command) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w") as out:
        done = subprocess.run([str(c) for c in command], stdout=out, stderr=out)
    if done.returncode:
        raise SystemExit(f"failed: see {log}")


def git(*arguments: str) -> str:
    done = subprocess.run(
        ["git", *arguments], cwd=ROOT, check=True, capture_output=True, text=True
    )
    return done.stdout.strip()


def make_noisy(name: str, work: Path, output: Path) -> None:
    """Images, DIC, then F and areas from Ux and Uy."""
    run(
        work / f"logs/{name}_images.log",
        sys.executable,
        ROOT / "scripts/dic/make_images.py",
        output / "settings.toml",
        "--output",
        work / "made",
        "--tests",
        name,
        "--dic",
    )
    folder = output / TESTS[name]
    folder.mkdir(parents=True)
    # Without Uz the program removes no bending.
    for item in ("X.csv", "Y.csv", "FGlob.csv"):
        shutil.copy(work / "made" / name / "fields" / item, folder)
    for item in ("Ux", "Uy"):
        shutil.copytree(work / "made" / name / "fields" / item, folder / item)
    prepared = work / "prepared" / name
    run(
        work / f"logs/{name}_strain.log",
        SOLVER,
        folder,
        *("--thickness", 1.5, "--youngs-modulus", 200000, "--poisson-ratio", 0.3),
        *("--method", "linear", "--smoothing", 2.65, "--modes", "all"),
        *("--write", prepared),
    )
    # Its strain/ follows from F, and its stress/ is that of a von Mises fit: both stay behind.
    shutil.copy(prepared / "area.csv", folder)
    shutil.copytree(prepared / "F", folder / "F")


def shorten(file: Path) -> None:
    """Round all values to DIGITS significant digits. Empty cells stay empty."""

    def cell(text: str) -> str:
        text = text.strip()
        return text if text in ("", "nan") else f"{float(text):.{DIGITS}g}"

    lines = file.read_text().splitlines()
    file.write_text("".join(",".join(map(cell, li.split(","))) + "\n" for li in lines))


def trim(folder: Path) -> str:
    rows, columns = np.genfromtxt(folder / "X.csv", delimiter=",").shape
    kept = f"{OUTSIDE}:{rows - OUTSIDE},0:{columns}"
    return f'trim = "{kept}"   # rows, columns: without {OUTSIDE} rows at each loaded end\n'


def copy_exact(source: Path, folder: Path) -> None:
    folder.mkdir(parents=True)
    exact, moved = source / "exact", source / "displacements"
    for name in ("X.csv", "Y.csv", "FGlob.csv"):
        a, b = (np.genfromtxt(f / name, delimiter=",") for f in (exact, moved))
        if not np.allclose(a, b, rtol=0, atol=1e-9, equal_nan=True):
            raise SystemExit(f"{name} differs between {exact} and {moved}")
    for name in ("X.csv", "Y.csv", "area.csv", "FGlob.csv"):
        shutil.copy(exact / name, folder)
    for name in ("F", "strain", "stress"):
        shutil.copytree(exact / name, folder / name)
    for name in ("Ux", "Uy"):
        shutil.copytree(moved / name, folder / name)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    for name in ("--fe", "--work", "--output"):
        parser.add_argument(name, type=Path, required=True)
    args = parser.parse_args()
    fe, work, output = (p.resolve() for p in (args.fe, args.work, args.output))
    for folder in (work, output):
        if folder.exists():
            raise SystemExit(f"{folder} exists; choose a new folder")
    if git("status", "--porcelain"):
        raise SystemExit("commit first: the README of the dataset names the commit")
    subprocess.run(["cargo", "build", "--release", "--quiet"], cwd=ROOT, check=True)

    output.mkdir(parents=True)
    shutil.copy(HERE / "settings.toml", output)
    text = (HERE / "dataset.md").read_text()
    (output / "README.md").write_text(text.replace("COMMIT", git("rev-parse", "HEAD")))
    for name in TESTS:
        run(
            work / f"logs/{name}_model.log",
            sys.executable,
            ROOT / "scripts/dic/fe_model.py",
            fe / MODELS[name],
            output / f"fe_models/{name}.npz",
        )
    copy_exact(fe / "von_mises", output / "von_mises/exact")
    with ThreadPoolExecutor(len(TESTS)) as pool:
        list(pool.map(lambda name: make_noisy(name, work, output), TESTS))

    # After the DIC, so that F above came from the settings which are written there.
    for part, what in (
        ("exact", "exact fields of the FE model"),
        ("noisy", "stereo DIC of simulated images with noise"),
    ):
        (output / "von_mises" / part / "dataset.toml").write_text(
            f'description = "von Mises, deep notches: {what}"\n{SOURCE}{MATERIAL}{TRUTH}'
            + (trim(output / "von_mises/noisy") if part == "noisy" else "")
        )
    (output / "yld2000/dataset.toml").write_text(
        f"# For the three tests in this folder.\n{MATERIAL}"
    )
    for pull in (30, 45, 60):
        (output / f"yld2000/{pull}/dataset.toml").write_text(
            f'description = "Yld2000-2D, pulled at {pull} degrees to the rolling '
            f'direction: stereo DIC of simulated images with noise"\n{SOURCE}'
            f"material_angle = {90 - pull}   # degrees from x to the rolling direction, "
            f"positive towards y\n{trim(output / f'yld2000/{pull}')}"
        )
    with ProcessPoolExecutor() as pool:
        list(pool.map(shorten, sorted(output.rglob("*.csv")), chunksize=20))
    print(output)


if __name__ == "__main__":
    main()
