# /// script
# dependencies = [
#   "scipy",
#   "numpy",
#   "pandas",
# ]
# ///
"""Export a VFM .mat file to the CSV layout read by the Rust code.

Output: X, Y, area and FGlob, then strain/{c11,c22,c12}/<step>.csv and, when the
file holds FE stress, stress/{c11,c22,c12}/<step>.csv. Every step file is the
full 2D grid with empty cells outside the specimen.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat

STRESS_NAMES = {"c11": "Sxx", "c22": "Syy", "c12": "Sxy"}


def write_steps(folder: Path, steps: list[np.ndarray]) -> None:
    folder.mkdir(exist_ok=True, parents=True)
    for t, grid in enumerate(steps):
        # Full precision; empty cells for NaN.
        cells = np.where(np.isnan(grid), "", grid)
        np.savetxt(folder / f"{t}.csv", cells, delimiter=",", fmt="%s")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="source .mat file")
    parser.add_argument("output", type=Path, help="output directory")
    args = parser.parse_args()

    data = loadmat(args.input)
    info = data["dataInfo"][0, 0]
    shape = info["X"].shape
    # The image dataset keeps area at the top level, the FE dataset in dataInfo.
    area = data["area"] if "area" in data else info["area"]
    # MATLAB linear indices: 1-based and column-major.
    index = info["indexlist"].ravel().astype(int) - 1
    if index.min() < 0 or index.max() >= info["X"].size:
        raise SystemExit("indexlist does not fit the grid")

    args.output.mkdir(exist_ok=True, parents=True)
    for name, grid in (("X", info["X"]), ("Y", info["Y"]), ("area", area)):
        np.savetxt(args.output / f"{name}.csv", grid, delimiter=",", fmt="%.6f")
    pd.DataFrame(data["FGlob"]).to_csv(
        args.output / "FGlob.csv", index=False, header=False
    )

    strain = data["deformation"]["strain"][0, 0]
    for name in ("c11", "c22", "c12"):
        values = strain[name][0, 0]  # (points, steps)
        steps = []
        for column in values.T:
            grid = np.full(info["X"].size, np.nan)
            grid[index] = column
            steps.append(grid.reshape(shape, order="F"))
        write_steps(args.output / "strain" / name, steps)
    print(f"strain: {len(index)} points on a {shape} grid, {values.shape[1]} steps")

    if "stress" in data:
        valid = np.zeros(info["X"].size, dtype=bool)
        valid[index] = True
        valid = valid.reshape(shape, order="F")
        for name, source in STRESS_NAMES.items():
            values = data["stress"][source][0, 0]  # (rows, columns, steps)
            steps = [
                np.where(valid, values[:, :, t], np.nan)
                for t in range(values.shape[2])
            ]
            write_steps(args.output / "stress" / name, steps)
        print(f"stress: {values.shape[2]} steps")
    print(f"written to {args.output}")


if __name__ == "__main__":
    main()
