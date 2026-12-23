"""Scatter of DIC on images of a specimen at rest, real or virtual.

Virtual images, 10 of a deep-notched sheet as large as in the real ones of 2018:

    uv run --project scripts/dic scripts/dic/static_noise.py --draw data/static_realistic \\
        --realistic --noise 0.41 0.0385 1 --vibration 0.02

Then, for real and virtual images alike:

    uv run --project scripts/dic scripts/dic/static_noise.py <image> <image> ...

2D DIC with the settings of `dic.Job` and points 8 pixels apart, every image against the
first. Each displacement field then loses its rigid motion, or its affine part, and the RMS
of the rest is printed, in pixels. Rows: all points whose subset lies on the specimen, those
at least 40 pixels from the outline, and the others near the vertical sides and notches.

`--compare REAL.json VIRTUAL.json` judges two results, written with `--output`: virtual
images must scatter as real ones within TOLERANCE.
"""

import argparse
import json
import time
from pathlib import Path

import cv2
import numpy as np
from scipy.ndimage import binary_fill_holes, gaussian_filter, label

from camera import record
from dic import Job, Points, correlate
from image_statistics import grey_levels, places
from look import add_options, read_options
from render import look_pattern, render

SHAPE = 2056, 2452
# Outline of the virtual sheet, in pixels: sides, and radius and row of the two notches.
LEFT, RIGHT, RADIUS, ROW = 113.0, 2345.0, 545.0, 890.0
WHOLE = 14  # pixels from the outline: half a subset, diagonal of the corner left out
AWAY = 40
# Written and committed before DIC was run on any real or virtual image of this script:
# largest relative difference of the RMS of U and of V, all points, without rigid motion.
TOLERANCE = 0.2


def sheet() -> tuple[np.ndarray, np.ndarray]:
    """Nodes and four-node elements. The sheet goes on beyond the image."""
    angles = np.linspace(-np.pi / 2, np.pi / 2, 121)
    rows = np.r_[-20.0, ROW + RADIUS * np.sin(angles), SHAPE[0] + 20.0]
    depth = np.r_[0.0, RADIUS * np.cos(angles), 0.0]
    across = np.linspace(0, 1, 21)
    left, right = LEFT + depth[:, None], RIGHT - depth[:, None]
    x = left + (right - left) * across
    nodes = np.stack([x, np.broadcast_to(rows[:, None], x.shape)], 2).reshape(-1, 2)
    n = np.arange(x.size).reshape(x.shape)
    corners = n[:-1, :-1], n[:-1, 1:], n[1:, 1:], n[1:, :-1]
    return nodes, np.stack(corners, 2).reshape(-1, 4)


def draw(args: argparse.Namespace) -> None:
    """The images, 8 bit, each with its own noise and vibration."""
    look = read_options(args)
    a, b, seed = args.noise
    nodes, elements = sheet()
    still = np.zeros((1, len(nodes), 2))
    pattern = look_pattern(nodes, look, seed=args.seed)
    grey = render(
        nodes,
        elements,
        still,
        pattern,
        SHAPE,
        blur=look.blur,
        background=args.background,
        threads=args.threads,
    )
    args.draw.mkdir(parents=True, exist_ok=True)
    for number in range(args.count):
        random = np.random.default_rng([int(seed), number])
        image = record(look.lit(grey)[0], (a, b), random, args.vibration)
        cv2.imwrite(str(args.draw / f"{number:02d}.tiff"), image)
    print(f"{args.count} images in {args.draw}")


def outline(image: np.ndarray) -> np.ndarray:
    """Mask of the specimen, to a few pixels."""
    smooth = gaussian_filter(image, 8)
    bright = smooth > 0.35 * np.median(smooth[smooth > smooth.mean() / 2])
    parts, _ = label(binary_fill_holes(bright))
    return parts == np.bincount(parts.ravel())[1:].argmax() + 1


def rest(u: np.ndarray, v: np.ndarray, x: np.ndarray, y: np.ndarray, affine: bool):
    """Displacements (points,) without shift and rotation, or without the affine part."""
    if affine:
        columns = np.stack([np.ones_like(x), x, y], 1)
        return [d - columns @ np.linalg.lstsq(columns, d)[0] for d in (u, v)]
    x, y = x - x.mean(), y - y.mean()
    turn = (x * v - y * u).sum() / (x**2 + y**2).sum()
    return u - u.mean() + turn * y, v - v.mean() - turn * x


def measure(images: np.ndarray, threads: int) -> dict:
    """RMS of U and V for every group of points."""
    reference = images[0]
    region = outline(reference.astype(float))
    # The sides of the image are edges too, but not of the specimen.
    depth = cv2.distanceTransform(np.uint8(region), cv2.DIST_L2, 5)
    height, width = reference.shape
    step, border = Job.step, 24
    px = np.arange(border, width - border, step)
    py = np.arange(border, height - border, step)
    at = depth[np.ix_(py, px)]
    # Only rows and columns which pyvale will return.
    good = at >= WHOLE
    rows, columns = good.any(1), good.any(0)
    px, py = px[columns], py[rows]
    at, good = (values[np.ix_(rows, columns)] for values in (at, good))
    middle = np.unravel_index(at.argmax(), at.shape)
    job = Job(1.0, (int(px[middle[1]]), int(py[middle[0]])), region=region)
    start = time.monotonic()
    u, v = correlate(job, Points(px, py), reference, list(images[1:]), threads)
    seconds = time.monotonic() - start
    found = good & np.isfinite(u).all(0) & np.isfinite(v).all(0)
    # From -1 to 1 across the image, for the fits.
    x, y = (g[np.ix_(py, px)][found] for g in places(reference.shape))
    y = y * height / width
    near = (at < AWAY)[found]
    groups = {"all": np.ones(len(x), bool), "interior": ~near, "edge": near}
    rms = {}
    for name, affine in (("rigid", False), ("affine", True)):
        parts = np.array([rest(a[found], b[found], x, y, affine) for a, b in zip(u, v)])
        rms[name] = {
            group: [float(np.sqrt((parts[:, c, chosen] ** 2).mean())) for c in (0, 1)]
            for group, chosen in groups.items()
        }
    return {
        "points": {k: int(g.sum()) for k, g in groups.items()},
        "not_found": int(good.sum() - found.sum()),
        "images": len(images) - 1,
        "seconds": seconds,
        "rms": rms,
    }


def compare(real: dict, virtual: dict) -> None:
    print("| virtual / real | U, rigid | V, rigid | U, affine | V, affine |")
    print("|---" * 5 + "|")
    for group in real["points"]:
        ratios = [
            virtual["rms"][motion][group][c] / real["rms"][motion][group][c]
            for motion in ("rigid", "affine")
            for c in (0, 1)
        ]
        print(f"| {group} | " + " | ".join(f"{r:.3f}" for r in ratios) + " |")
        if group == "all":
            judged = ratios[:2]
    met = all(abs(ratio - 1) <= TOLERANCE for ratio in judged)
    print(
        f"tolerance {TOLERANCE:.0%} on all points, rigid: {'met' if met else 'MISSED'}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("images", type=Path, nargs="*")
    parser.add_argument("--output", type=Path, help="JSON file with all numbers")
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument(
        "--compare", type=Path, nargs=2, metavar=("REAL.json", "VIRTUAL.json")
    )
    drawing = parser.add_argument_group("virtual images")
    drawing.add_argument("--draw", type=Path, metavar="FOLDER")
    drawing.add_argument("--count", type=int, default=10)
    drawing.add_argument("--seed", type=int, default=1, help="of the pattern")
    drawing.add_argument(
        "--noise", type=float, nargs=3, metavar=("A", "B", "SEED"), default=(0, 0, 1)
    )
    drawing.add_argument("--vibration", type=float, default=0.0)
    drawing.add_argument("--background", type=float, default=0.0)
    add_options(parser)
    args = parser.parse_args()
    if sum(map(bool, (args.draw, args.images, args.compare))) != 1:
        parser.error("give one of --draw, --compare and images")
    if args.compare:
        compare(*(json.loads(path.read_text()) for path in args.compare))
        return
    if args.draw:
        draw(args)
        return
    if len(args.images) < 2:
        parser.error("at least two images")
    images = np.array([grey_levels(path) for path in args.images])
    found = measure(np.uint8(np.rint(images)), args.threads)
    print(
        f"{found['images']} images, {found['points']['all']} points, "
        f"{found['not_found']} not found, {found['seconds']:.0f} s"
    )
    print("| pixels RMS | points | U, rigid | V, rigid | U, affine | V, affine |")
    print("|---" * 6 + "|")
    for group, count in found["points"].items():
        values = [*found["rms"]["rigid"][group], *found["rms"]["affine"][group]]
        print(f"| {group} | {count} | " + " | ".join(f"{v:.4f}" for v in values) + " |")
    if args.output:
        args.output.write_text(json.dumps(found, indent=1) + "\n")


if __name__ == "__main__":
    main()
