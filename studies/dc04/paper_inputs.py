"""The author's own deformation gradients of 2018, areas and forces, as they entered his fits,
written to data/dc04_paper for the set `paper` of `yld2000.rs`. Private data: nothing of it is
in git.

    uv run --project scripts/export_data python studies/dc04/paper_inputs.py STRESS_3TESTS

STRESS_3TESTS: `Yld2000_stress_3tests.mat`.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat

OUT = Path(__file__).resolve().parents[2] / "data/dc04_paper"


def write(name: str, test: dict) -> None:
    prop = test["testProp"]
    x, y = prop["X"], prop["Y"]
    index = np.asarray(prop["indexlist"]).astype(int) - 1
    folder = OUT / name
    f = {c: test["deformation"]["F"][c] for c in ("c11", "c12", "c21", "c22")}
    rows, cols = np.unravel_index(index, x.shape, order="F")
    ok = np.all([np.isfinite(v).all(1) for v in f.values()], 0) if len(f["c11"]) == len(index) else None
    if ok is None:
        raise SystemExit(f"{name}: {len(index)} points, F has {len(f['c11'])}")
    keep = np.zeros(x.shape, bool)
    keep[rows[ok], cols[ok]] = True
    folder.mkdir(parents=True, exist_ok=True)
    for key, values in (("X", x), ("Y", y), ("area", test["area"])):
        np.savetxt(folder / f"{key}.csv", np.where(keep, values, np.nan), delimiter=",", fmt="%.10g")
    np.savetxt(folder / "FGlob.csv", np.ravel(test["FGlob"]), fmt="%.10g")
    for c, values in f.items():
        (folder / "F" / c).mkdir(parents=True, exist_ok=True)
        for t in range(values.shape[1]):
            grid = np.full(x.shape, np.nan)
            grid[rows, cols] = values[:, t]
            np.savetxt(folder / "F" / c / f"{t}.csv", np.where(keep, grid, np.nan), delimiter=",", fmt="%.12g")
    print(name, x.shape, keep.sum(), "points", values.shape[1], "steps, force", np.ravel(test["FGlob"])[[0, -1]])


def main() -> None:
    tests = loadmat(sys.argv[1], simplify_cells=True)["testData"]
    for key, name in (("spec1", "DN-45-4"), ("spec2", "DN-30-2"), ("spec3", "DN-60-1")):
        write(name, tests[key])


if __name__ == "__main__":
    main()
