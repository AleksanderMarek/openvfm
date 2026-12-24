"""Add the noise of digital image correlation to exact displacements.

    uv run --project scripts/fe scripts/fe/noise.py --input <folder> \\
        --output <folder> --seed 1

A small displacement error of a subset is a least squares fit of the shape functions
to the noise of its pixels. So this draws independent noise at every pixel and fits a
quadratic to it over the subset of each point, cut at the outline of the specimen. That
gives neighbouring points the correlation of overlapping subsets (0.33 at a step of 8
with a subset of 21) and cut subsets more noise. Every image is drawn anew, and the
noise of the reference image is subtracted from all load steps.

Give every test its own seed: tests on one grid with one seed get the same noise, which then
does not average out when they are fitted together.

The default size is that of pyvale on the images of `data/image_clean` with independent
noise of 1.9 to 2.0 grey levels. The error which correlation makes without noise is not
included.
"""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
from fe import write_grid
from scipy.sparse import csr_array

MM_PER_PIXEL = 0.020225


def subset_weights(valid: np.ndarray, subset: int, step: int) -> csr_array:
    """From pixels to points: the value at its centre of a quadratic fitted to each
    subset. A pixel belongs to the specimen if the grid point nearest to it does. Scaled
    to a standard deviation of 1 in complete subsets for unit noise of the pixels."""
    if subset % 2 == 0:
        raise ValueError("a subset has an odd number of pixels")
    half = subset // 2
    pad = -(-half // step) + 1
    mask = np.kron(np.pad(valid, pad), np.ones((step, step), bool))
    along = np.arange(-half, half + 1)
    y, x = (a.ravel() / subset for a in np.meshgrid(along, along, indexing="ij"))
    terms = np.stack([np.ones_like(x), x, y, x * x, x * y, y * y], 1)
    complete = np.linalg.pinv(terms)[0]
    norm = np.sqrt((complete**2).sum())
    rows, cols, weights = [], [], []
    for point, (r, c) in enumerate(np.argwhere(valid)):
        centre = ((r + pad) * step + step // 2, (c + pad) * step + step // 2)
        window = np.ix_(centre[0] + along, centre[1] + along)
        inside = mask[window].ravel()
        w = complete if inside.all() else np.linalg.pinv(terms[inside])[0]
        pixels = np.ravel_multi_index(np.broadcast_arrays(*window), mask.shape).ravel()
        rows.append(np.full(len(w), point))
        cols.append(pixels[inside])
        weights.append(w / norm)
    return csr_array(
        (np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))),
        shape=(int(valid.sum()), mask.size),
    )


def read_grid(path: Path) -> np.ndarray:
    return np.genfromtxt(path, delimiter=",")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument(
        "--pixels",
        type=float,
        nargs=2,
        default=(0.0120, 0.0109),
        metavar=("UX", "UY"),
        help="standard deviation in one image, in complete subsets [default: 0.0120 0.0109]",
    )
    parser.add_argument(
        "--mm-per-pixel",
        type=lambda text: text if text == "grid" else float(text),
        default=MM_PER_PIXEL,
        help="a number, or `grid`: the pitch in model.json of the input over --step "
        "[default: %(default)s]",
    )
    parser.add_argument("--subset", type=int, default=21, help="pixels [default: 21]")
    parser.add_argument(
        "--step", type=int, default=8, help="pixels between points [default: 8]"
    )
    args = parser.parse_args()

    scale = args.mm_per_pixel
    if scale == "grid":
        scale = json.loads((args.input / "model.json").read_text())["pitch"] / args.step
    print(f"seed {args.seed}, {1000 * scale:.2f} um per pixel")
    valid = np.isfinite(read_grid(args.input / "X.csv"))
    weights = subset_weights(valid, args.subset, args.step)
    random = np.random.default_rng(args.seed)
    for name in ("X.csv", "Y.csv", "FGlob.csv"):
        args.output.mkdir(parents=True, exist_ok=True)
        shutil.copy(args.input / name, args.output / name)
    steps = len((args.input / "FGlob.csv").read_text().split())
    for name, pixels in zip(("Ux", "Uy"), args.pixels):
        size = pixels * scale
        reference = weights @ random.standard_normal(weights.shape[1])
        for t in range(steps):
            values = read_grid(args.input / name / f"{t}.csv")
            values[valid] += size * (
                weights @ random.standard_normal(weights.shape[1]) - reference
            )
            write_grid(args.output / name / f"{t}.csv", values)


if __name__ == "__main__":
    main()
