"""Compare openvfm with the command line, on the public dataset.

    python3 scripts/dataset/download.py
    uv run --project python python/against_command_line.py [--threads N] [--times]

Every fit of the command line, at every start and with the uniform and total virtual
fields, is repeated from Python with the same starts and bounds, and compared in full
precision: von Mises from F, from strain and from displacements, and the three Yld2000-2D
tests together from their first start.

--times compares times instead, from the displacements of von_mises/noisy: five runs of each
in turn, with 20 repeats in each run.
"""

import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
import tomllib
from pathlib import Path

import numpy as np

import openvfm as vfm

ROOT = Path(__file__).resolve().parents[1]

DATASET = ROOT / "data/vfm_dataset_1.0"
# Folder and what to identify from.
CASES = [
    ("von_mises/exact", "F"),
    ("von_mises/exact", "strain"),
    ("von_mises/noisy", "F"),
    ("von_mises/noisy", "displacements"),
]
YLD2000 = ("30", "45", "60")

# Bounds of the command line for Ludwik hardening, src/cli/laws.rs and materials.rs.
LOWER, UPPER = [10, 10, 0.05], [2000, 10_000, 1]
START = [300, 1000, 0.6]


def grid(file: Path) -> np.ndarray:
    return np.genfromtxt(file, delimiter=",", dtype=float, ndmin=2)


def steps(folder: Path) -> np.ndarray:
    return np.stack([grid(folder / f"{t}.csv") for t in range(len(list(folder.glob("*.csv"))))])


def gradient(folder: Path) -> np.ndarray:
    """F as [steps, rows, columns, 2, 2]."""
    parts = [steps(folder / name) for name in ("c11", "c12", "c21", "c22")]
    return np.stack(parts, axis=-1).reshape(*parts[0].shape, 2, 2)


def trimmed(entry: dict) -> tuple[slice, slice]:
    if "trim" not in entry:
        return np.s_[:, :]
    rows, cols = ([int(n) for n in part.split(":")] for part in entry["trim"].split(","))
    return np.s_[rows[0] : rows[1], cols[0] : cols[1]]


def problem_of(folder: Path, entry: dict, data: str) -> vfm.Problem:
    """`entry` is the content of dataset.toml."""
    keys = ("youngs_modulus", "poisson_ratio", "material_angle")
    settings = {key: entry[key] for key in keys if key in entry}
    force = np.loadtxt(folder / "FGlob.csv")
    if data == "displacements":
        arrays, options = displacements(folder, entry)
        return vfm.deformation(*arrays, **options).problem(force, **settings)
    part = trimmed(entry)
    grids = [grid(folder / f"{name}.csv")[part] for name in ("X", "Y", "area")]
    if data == "F":
        f = gradient(folder / "F")[:, *part]
        return vfm.Problem.large_deformation(f, *grids, force, **settings)
    strain = [steps(folder / "strain" / c)[:, *part] for c in ("c11", "c22", "c12")]
    return vfm.Problem.small_strain(np.stack(strain, axis=-1), *grids, force, **settings)


def displacements(folder: Path, entry: dict) -> tuple[list[np.ndarray], dict]:
    """The arguments of vfm.deformation()."""
    grids = [grid(folder / "X.csv"), grid(folder / "Y.csv")]
    options = {"thickness": entry["thickness"], "trim": trimmed(entry)}
    return [*grids, steps(folder / "Ux"), steps(folder / "Uy")], options


def command_line(arguments: list[str]) -> str:
    command = ["cargo", "run", "--release", "--quiet", *arguments]
    environment = os.environ | {"RAYON_NUM_THREADS": str(vfm.threads())}
    done = subprocess.run(command, cwd=ROOT, env=environment, capture_output=True, text=True)
    if done.returncode != 0:
        sys.exit(f"{' '.join(command)}\n{done.stderr}")
    return done.stdout


def settings_of(folder: Path) -> dict:
    return tomllib.loads((folder / "dataset.toml").read_text())


def compare(name, problems, material, lower, upper, arguments: list[str]) -> bool:
    """Every fit in fits.csv of the command line. `problems` have their virtual fields."""
    with tempfile.TemporaryDirectory() as out:
        folder = DATASET / name.split()[0]
        command_line(["--", str(folder), *arguments, "--repeats", "1", "--write", out])
        rows = (Path(out) / "fits.csv").read_text().splitlines()[1:]
    count, same = len(material.names), bool(rows)
    for row in rows:
        cells = row.split(",")
        numbers = [float(v) for v in cells[: 2 * count + 1]]
        start, expected = numbers[:count], numbers[count:]
        fit = vfm.identify(problems, material, start, lower=lower, upper=upper)
        found = [*fit.values, fit.ssr]
        equal = found == expected and fit.evaluations == int(cells[2 * count + 1])
        worst = max(abs(a / b - 1) for a, b in zip(found, expected))
        verdict = "identical" if equal else f"DIFFERENT by up to {worst:.1e}"
        text = ", ".join(f"{v:.6g}" for v in [*found[:3], found[-1]])
        print(f"{name:<42}{text:<44}{verdict}", flush=True)
        same &= equal
    return same


def compare_all(threads: int) -> bool:
    common = ["--hardening", "ludwik", "--threads", str(threads)]
    same = True
    for name, data in CASES:
        folder = DATASET / name
        problem = problem_of(folder, settings_of(folder), data)
        for fields in ("uniform", "total"):
            problem.set_fields(fields)
            arguments = [*common, "--from", data, "--fields", fields]
            material = vfm.Material("von-mises", "ludwik")
            title = f"{name} {data} {fields}"
            same &= compare(title, problem, material, LOWER, UPPER, arguments)

    # Without the scale of the alphas, as the command line fits it.
    material = vfm.Material("yld2000-rolling", "ludwik")
    others = settings_of(DATASET / "yld2000")
    problems = []
    for test in YLD2000:
        folder = DATASET / "yld2000" / test
        problems.append(problem_of(folder, others | settings_of(folder), "F"))
        problems[-1].set_fields("total")
    start = ",".join(map(str, [*START, *[1] * 7]))
    arguments = [*common, "--yield", "yld2000", "--fields", "total", "--start", start]
    lower, upper = [*LOWER, *[0.3] * 7], [*UPPER, *[3] * 7]
    return compare("yld2000 F total", problems, material, lower, upper, arguments) and same


def times(threads: int) -> None:
    """From displacements to the parameters of the first start, step by step."""
    folder = DATASET / "von_mises/noisy"
    entry = settings_of(folder)
    settings = {key: entry[key] for key in ("youngs_modulus", "poisson_ratio")}
    arrays, options = displacements(folder, entry)
    force = np.loadtxt(folder / "FGlob.csv")
    material = vfm.Material("von-mises", "ludwik")
    lower, upper, start = LOWER, UPPER, START
    found: dict[tuple[str, str], list[float]] = {}

    def note(step: str, function, *args, **kwargs):
        clock = time.perf_counter()
        out = function(*args, **kwargs)
        found.setdefault((step, "Python"), []).append(1e3 * (time.perf_counter() - clock))
        return out

    for _ in range(5):
        for fields in ("uniform", "total"):
            text = command_line(
                ["--", str(folder), "--hardening", "ludwik", "--fields", fields]
                + ["--from", "displacements", "--threads", str(threads), "--repeats", "20"]
            )
            rows = {"F and areas": r"^F and areas", "prepare": r"^prepare"}
            rows[f"fit, {fields}"] = "^" + ", ".join(map(str, start))
            for step, pattern in rows.items():
                line = re.search(pattern + r".*?([\d.]+) +([\d.]+)$", text, re.MULTILINE)
                found.setdefault((step, "command line"), []).append(float(line[1]))
                found.setdefault((step, "median"), []).append(float(line[2]))
        for _ in range(20):
            made = note("F and areas", vfm.deformation, *arrays, **options)
            problem = note("prepare", made.problem, force, **settings)
            f = note("F to NumPy", getattr, made, "f")
            grids = (made.x, made.y, made.area)
            large = vfm.Problem.large_deformation
            note("prepare from NumPy", large, f, *grids, force, **settings)
            for fields in ("uniform", "total"):
                problem.set_fields(fields)
                step = f"fit, {fields}"
                note(step, vfm.identify, problem, material, start, lower=lower, upper=upper)
            note("stress to NumPy", problem.stress, start, material)
    print(f"von_mises/noisy, ms: minimum / median\n{'':<20}{'command line':>18}{'Python':>18}")
    for step in dict.fromkeys(step for step, _ in found):
        cells = []
        if rust := found.get((step, "command line")):
            cells.append((min(rust), float(np.median(found[step, "median"]))))
        python = found[step, "Python"]
        cells.append((min(python), float(np.median(python))))
        text = [f"{low:.2f} / {middle:.2f}" for low, middle in cells]
        print(f"{step:<20}{text[0] if len(text) > 1 else '':>18}{text[-1]:>18}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--times", action="store_true", help="compare times instead")
    options = parser.parse_args()
    if not DATASET.is_dir():
        sys.exit(f"no {DATASET.relative_to(ROOT)}: scripts/dataset/download.py fetches it")
    vfm.set_threads(options.threads)
    if options.times:
        times(options.threads)
        return
    sys.exit(0 if compare_all(options.threads) else 1)


if __name__ == "__main__":
    main()
