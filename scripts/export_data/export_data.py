# /// script
# dependencies = [
#   "scipy",
#   "numpy",
#   "pandas",
# ]
# ///
"""Export a VFM .mat file to the CSV layout read by the Rust code.

Output: X, Y, area and FGlob, then strain/{c11,c22,c12}/<step>.csv and, when the
file holds them, the deformation gradient F/{c11,c12,c21,c22}/<step>.csv and the
FE stress stress/{c11,c22,c12}/<step>.csv. Every step file is the full 2D grid
with empty cells outside the specimen.

With F, the stored strain is checked to be ln V, and the stored rotation to be
R^T, where F = V R.

A raw DIC file, holding Ux and Uy but no deformation, gives X, Y, FGlob and
Ux/<step>.csv, Uy/<step>.csv on the untrimmed grid. X and Y keep full precision
there, since the deformation gradient is differentiated from them.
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


def point_steps(
    values: np.ndarray, index: np.ndarray, shape: tuple[int, int]
) -> list[np.ndarray]:
    """One grid per column of a (points, steps) array."""
    steps = []
    for column in values.T:
        grid = np.full(shape[0] * shape[1], np.nan)
        grid[index] = column
        steps.append(grid.reshape(shape, order="F"))
    return steps


def write_displacements(data: dict, output: Path) -> None:
    output.mkdir(exist_ok=True, parents=True)
    for name in ("X", "Y"):
        cells = np.where(np.isnan(data[name]), "", data[name])
        np.savetxt(output / f"{name}.csv", cells, delimiter=",", fmt="%s")
    pd.DataFrame(data["FGlob"]).to_csv(output / "FGlob.csv", index=False, header=False)
    for name in ("Ux", "Uy"):
        values = data[name]  # (rows, columns, steps)
        steps = [values[:, :, t] for t in range(values.shape[2])]
        write_steps(output / name, steps)
    print(f"displacements: {data['X'].shape} grid, {values.shape[2]} steps")
    print(f"written to {output}")


def check_kinematics(deformation: np.void) -> None:
    """Compare ln V and R from F = V R with the strain and rotation in the file."""

    def tensor(field: np.ndarray, names: tuple[str, ...]) -> np.ndarray:
        parts = [field[0, 0][name] for name in names]
        return np.stack(parts, axis=-1).reshape(*parts[0].shape, 2, 2)

    full = ("c11", "c12", "c21", "c22")
    f = tensor(deformation["F"], full)
    left, stretch, right = np.linalg.svd(f)
    log_v = (left * np.log(stretch)[..., None, :]) @ np.swapaxes(left, -1, -2)
    expected = tensor(deformation["strain"], ("c11", "c12", "c12", "c22"))
    print(f"F: max |ln V - strain| = {np.abs(log_v - expected).max():.1e}")
    if "Rmatdef" in deformation.dtype.names:
        rotation = np.swapaxes(left @ right, -1, -2)
        stored = tensor(deformation["Rmatdef"], full)
        print(f"F: max |R^T - Rmatdef| = {np.abs(rotation - stored).max():.1e}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="source .mat file")
    parser.add_argument("output", type=Path, help="output directory")
    args = parser.parse_args()

    data = loadmat(args.input)
    if "Ux" in data and "deformation" not in data:
        write_displacements(data, args.output)
        return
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

    deformation = data["deformation"][0, 0]
    strain = deformation["strain"]
    for name in ("c11", "c22", "c12"):
        values = strain[name][0, 0]  # (points, steps)
        write_steps(args.output / "strain" / name, point_steps(values, index, shape))
    print(f"strain: {len(index)} points on a {shape} grid, {values.shape[1]} steps")

    if "F" in deformation.dtype.names:
        gradient = deformation["F"][0, 0]
        identity = {"c11": 1.0, "c12": 0.0, "c21": 0.0, "c22": 1.0}
        if all(np.all(gradient[name] == v) for name, v in identity.items()):
            print("F: identity everywhere, a small-strain placeholder; not written")
        else:
            for name in identity:
                steps = point_steps(gradient[name], index, shape)
                write_steps(args.output / "F" / name, steps)
            check_kinematics(deformation)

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
