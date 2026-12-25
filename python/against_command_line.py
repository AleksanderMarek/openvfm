"""Compare vfm_rust with the command line, on the datasets of datasets.toml which are here.

    uv run --project python python/against_command_line.py [DATASET ...] [--threads N] [--times]

Every fit of the command line, at every start and with the uniform and total virtual
fields, is repeated from Python with the same starts and bounds, and compared in full
precision. data/dn45 is compared with `--example hill48 -- real 1`, to the digits which that
prints.

--times compares times instead: five runs of each in turn, with 20 repeats in each run.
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

import vfm_rust as vfm

ROOT = Path(__file__).resolve().parents[1]

# Bounds of the command line, src/cli/laws.rs.
BOUNDS = {
    "linear": (None, None),
    "ludwik": ([10, 10, 0.05], [2000, 10_000, 1]),
}


def von_mises(law: str) -> vfm.Material:
    """`law` as the command line and datasets.toml write it."""
    return vfm.Material(vfm.YieldCriterion.VON_MISES, vfm.HardeningLaw(law))


def grid(file: Path) -> np.ndarray:
    return np.genfromtxt(file, delimiter=",", dtype=float, ndmin=2)


def steps(folder: Path) -> np.ndarray:
    return np.stack([grid(folder / f"{t}.csv") for t in range(len(list(folder.glob("*.csv"))))])


def gradient(folder: Path) -> np.ndarray:
    """F as [steps, rows, columns, 2, 2]."""
    parts = [steps(folder / name) for name in ("c11", "c12", "c21", "c22")]
    return np.stack(parts, axis=-1).reshape(*parts[0].shape, 2, 2)


def prepared(folder: Path, **settings) -> vfm.Problem:
    grids = [grid(folder / f"{name}.csv") for name in ("X", "Y", "area")]
    force = np.loadtxt(folder / "FGlob.csv")
    if (folder / "F").is_dir():
        f = gradient(folder / "F")
        return vfm.Problem.large_deformation(f, *grids, force, **settings)
    strain = np.stack([steps(folder / "strain" / c) for c in ("c11", "c22", "c12")], axis=-1)
    return vfm.Problem.small_strain(strain, *grids, force, **settings)


def displacements(folder: Path, entry: dict) -> tuple[list[np.ndarray], dict]:
    """The arguments of vfm.deformation()."""
    trim = None
    if "trim" in entry:
        rows, cols = ([int(n) for n in part.split(":")] for part in entry["trim"].split(","))
        trim = np.s_[rows[0] : rows[1], cols[0] : cols[1]]
    grids = [grid(folder / "X.csv"), grid(folder / "Y.csv")]
    uz = steps(folder / "Uz") if (folder / "Uz").is_dir() else None
    options = {"uz": uz, "thickness": entry["thickness"], "trim": trim}
    return [*grids, steps(folder / "Ux"), steps(folder / "Uy")], options


def command_line(arguments: list[str]) -> str:
    command = ["cargo", "run", "--release", "--quiet", *arguments]
    environment = os.environ | {"RAYON_NUM_THREADS": str(vfm.threads())}
    done = subprocess.run(command, cwd=ROOT, env=environment, capture_output=True, text=True)
    if done.returncode != 0:
        sys.exit(f"{' '.join(command)}\n{done.stderr}")
    return done.stdout


def elasticity(entry: dict) -> dict[str, float]:
    return {key: entry[key] for key in ("youngs_modulus", "poisson_ratio")}


def compare(name: str, entry: dict, threads: int) -> bool:
    folder = ROOT / entry["dir"]
    law = entry["truth"]["hardening"]
    settings = elasticity(entry)
    if entry["data"] == "strain":
        problem = prepared(folder, **settings)
    else:
        arrays, options = displacements(folder, entry)
        force = np.loadtxt(folder / "FGlob.csv")
        problem = vfm.deformation(*arrays, **options).problem(force, **settings)
    material = von_mises(law)
    count, same = len(material.names), True
    lower, upper = BOUNDS[law]
    for fields in ("uniform", "total"):
        with tempfile.TemporaryDirectory() as out:
            options = ["--hardening", law, "--fields", fields, "--threads", str(threads)]
            command_line(["--", name, *options, "--repeats", "1", "--write", out])
            rows = (Path(out) / "fits.csv").read_text().splitlines()[1:]
        problem.set_fields(vfm.VirtualFields(fields))
        for row in rows:
            cells = row.split(",")
            numbers = [float(v) for v in cells[: 2 * count + 1]]
            start, expected = numbers[:count], numbers[count:]
            fit = vfm.identify(problem, material, start, lower=lower, upper=upper)
            found = [*fit.values, fit.ssr]
            equal = found == expected and fit.evaluations == int(cells[2 * count + 1])
            worst = max(abs(a / b - 1) for a, b in zip(found, expected))
            verdict = "identical" if equal else f"DIFFERENT by up to {worst:.1e}"
            text = ", ".join(f"{v:.6g}" for v in found)
            print(f"{name:<24}{fields:<9}{text:<56}{verdict}")
            same &= equal
    return same


def first_start(material: vfm.Material, lower: np.ndarray, upper: np.ndarray) -> list[float]:
    """That of `Random(3)` in examples/hill48.rs: the first admissible point."""
    state = 3
    while True:
        start = []
        for low, high in zip(lower, upper):
            state = (state * 6_364_136_223_846_793_005 + 1_442_695_040_888_963_407) % 2**64
            start.append(low * (high / low) ** ((state >> 11) / 2**53))
        try:
            material.lankford(start, [0])
            return start
        except vfm.VfmError:
            continue


def dn45() -> bool:
    """Hill48 with Ludwik hardening from the first start of examples/hill48.rs."""
    problem = prepared(
        ROOT / "data/dn45", youngs_modulus=200_000, poisson_ratio=0.3, material_angle=45
    )
    text = command_line(["--example", "hill48", "--", "real", "1"])
    part = text.split("# Hill48 with Ludwik hardening")[1].split("# Other settings")[0]
    lower, upper = (np.array(eval(b)) for b in re.findall(r"\[[-\d., e]+\]", part)[:2])
    material = vfm.Material(vfm.YieldCriterion.HILL48, vfm.HardeningLaw.LUDWIK)
    start, same = first_start(material, lower, upper), True
    for fields in ("uniform", "total", "incremental"):
        line = part.lower().split(f"## {fields} fields")[1].split("\n")[1]
        problem.set_fields(vfm.VirtualFields(fields))
        fit = vfm.identify(
            problem, material, start, lower=lower, upper=upper, max_evaluations=500
        )
        found = ", ".join(f"{v:.3f}" for v in fit.values)
        equal = f"[{found}]" in line
        print(f"{'dn45':<24}{fields:<9}{found:<56}{'same digits' if equal else 'DIFFERENT:' + line}")
        same &= equal
    return same


def times(name: str, entry: dict, threads: int) -> None:
    """From displacements to the parameters of the first start, step by step."""
    folder, settings = ROOT / entry["dir"], elasticity(entry)
    arrays, options = displacements(folder, entry)
    force = np.loadtxt(folder / "FGlob.csv")
    law = entry["truth"]["hardening"]
    material = von_mises(law)
    lower, upper = BOUNDS[law]
    start = {"linear": [210, 1600], "ludwik": [300, 1000, 0.6]}[law]
    found: dict[tuple[str, str], list[float]] = {}

    def note(step: str, function, *args, **kwargs):
        clock = time.perf_counter()
        out = function(*args, **kwargs)
        found.setdefault((step, "Python"), []).append(1e3 * (time.perf_counter() - clock))
        return out

    for _ in range(5):
        for fields in ("uniform", "total"):
            text = command_line(
                ["--", name, "--hardening", law, "--fields", fields]
                + ["--threads", str(threads), "--repeats", "20"]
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
                problem.set_fields(vfm.VirtualFields(fields))
                step = f"fit, {fields}"
                note(step, vfm.identify, problem, material, start, lower=lower, upper=upper)
            note("stress to NumPy", problem.stress, start, material)
    print(f"{name}, ms: minimum / median\n{'':<20}{'command line':>18}{'Python':>18}")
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
    parser.add_argument("datasets", nargs="*", help="names in datasets.toml, or dn45")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--times", action="store_true", help="of datasets with displacements")
    options = parser.parse_args()
    vfm.set_threads(options.threads)
    known = tomllib.loads((ROOT / "datasets.toml").read_text())
    here = [name for name, entry in known.items() if (ROOT / entry["dir"]).is_dir()]
    here += ["dn45"] if (ROOT / "data/dn45").is_dir() else []
    names = options.datasets or here
    if missing := [name for name in names if name not in here]:
        sys.exit(f"not in datasets.toml, or no data: {', '.join(missing)}")
    if options.times:
        for name in names:
            if known.get(name, {}).get("data") == "displacements":
                times(name, known[name], options.threads)
        return
    print("not here:", ", ".join(sorted({*known, "dn45"} - {*here})) or "none")
    results = [dn45() if n == "dn45" else compare(n, known[n], options.threads) for n in names]
    sys.exit(0 if results and all(results) else 1)


if __name__ == "__main__":
    main()
