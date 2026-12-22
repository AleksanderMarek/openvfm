"""Compare two sets of displacements on the same grid, in pixels.

    uv run --project scripts/dic scripts/dic/compare.py <folder> <reference folder>

Edge points have at least one of their eight neighbours outside the specimen.
`constant` is the RMS of the difference averaged over the load steps, and `varying`
that of the rest: noise of the reference image is constant, noise of the deformed
images varies.
"""

import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_erosion

MM_PER_PIXEL = 0.020225


def read(folder: Path, name: str) -> np.ndarray:
    count = len(list((folder / name).glob("*.csv")))
    return np.stack(
        [np.genfromtxt(folder / name / f"{t}.csv", delimiter=",") for t in range(count)]
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("folder", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--steps", type=int, nargs="*", default=[0, 8, 28, 49])
    args = parser.parse_args()

    valid = np.isfinite(np.genfromtxt(args.reference / "X.csv", delimiter=","))
    interior = binary_erosion(valid, np.ones((3, 3)))
    print("| Component | Points | Load step | Bias | RMS | Max | Constant | Varying |")
    print("|---|---|---|---|---|---|---|---|")
    for name in ("Ux", "Uy"):
        both = [read(f, name) for f in (args.folder, args.reference)]
        difference = (both[0] - both[1]) / MM_PER_PIXEL
        for region, where in (("interior", interior), ("edge", valid & ~interior)):
            d = difference[:, where]
            if not np.isfinite(d).all():
                raise SystemExit(f"{name}: {np.isnan(d).sum()} values missing")
            parts = [d.mean(axis=0), d - d.mean(axis=0)]
            for label, part in [(str(t), d[t]) for t in args.steps] + [("all", d)]:
                row = f"| {name} | {region} ({where.sum()}) | {label} | "
                row += f"{part.mean():+.5f} | {np.sqrt((part**2).mean()):.5f} | "
                row += f"{abs(part).max():.4f} | "
                if label == "all":
                    row += " | ".join(f"{np.sqrt((p**2).mean()):.5f}" for p in parts)
                else:
                    row += "|"
                print(row + " |")


if __name__ == "__main__":
    main()
