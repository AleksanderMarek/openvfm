"""Displacements of the FE model behind the deformed images, on the DIC grid.

    uv run --project scripts/dic scripts/dic/fe_displacements.py \\
        --model <image deformation folder> --like data/full_data_displacement \\
        --output <folder>

The model is placed in the image by the three alignment points of its `.mtind`
file, as an affine map. Load step t is nodal report t + 1. Values between nodes are
interpolated with a C1 cubic. Displacements are given in pixels times the mm per
pixel of the job, which is what DIC measures: in the model, a pixel is 0.16%
shorter along x and 0.06% longer along y.
"""

import argparse
import re
import shutil
from pathlib import Path

import numpy as np
from scipy.interpolate import CloughTocher2DInterpolator

from correlate import write_grid

MM_PER_PIXEL = 0.020225


def nodes(path: Path) -> np.ndarray:
    """Rows of `label, x, y`, by label."""
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("*Element"):
            break
        if line and not line.startswith("*"):
            rows.append([float(v) for v in line.split(";")[:3]])
    return np.array(sorted(rows))


def affine_to_image(model: Path) -> np.ndarray:
    """Pixel = [x y 1] @ affine, with whole pixels at their centres."""
    project = (model / "image_deformation_vonMises_linear.mtind").read_text()
    points = np.array(
        [
            [float(v) for v in match.split(";")[2:6]]
            for match in re.findall(
                r"^<Alignment\$Point>=<(.*)>", project, re.MULTILINE
            )
        ]
    )
    # The file lists pixels and then x, y.
    return np.linalg.solve(np.c_[points[:, 2:], np.ones(len(points))], points[:, :2])


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--like", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    affine = affine_to_image(args.model)
    reference = nodes(args.model / "DN_vonMises_linear.mesh")
    in_image = np.c_[reference[:, 1:], np.ones(len(reference))] @ affine
    x, y = (
        np.genfromtxt(args.like / f"{n}.csv", delimiter=",") / MM_PER_PIXEL
        for n in ("X", "Y")
    )
    valid = np.isfinite(x)
    for name in ("Ux", "Uy"):
        (args.output / name).mkdir(parents=True, exist_ok=True)
    for name in ("X.csv", "Y.csv", "FGlob.csv"):
        shutil.copy(args.like / name, args.output / name)
    for t in range(len((args.like / "FGlob.csv").read_text().split())):
        deformed = nodes(args.model / f"vonMises_linear{t + 1}.csv")
        if not np.array_equal(deformed[:, 0], reference[:, 0]):
            raise SystemExit("node labels differ")
        moved = (deformed[:, 1:] - reference[:, 1:]) @ affine[:2] * MM_PER_PIXEL
        found = CloughTocher2DInterpolator(in_image, moved)(x[valid], y[valid])
        for name, values in zip(("Ux", "Uy"), found.T):
            grid = np.full(x.shape, np.nan)
            grid[valid] = values
            write_grid(args.output / name / f"{t}.csv", grid)


if __name__ == "__main__":
    main()
