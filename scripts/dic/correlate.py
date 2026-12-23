"""Correlate a series of images with their first one and write displacements.

Output, in mm: X.csv, Y.csv, Ux/<step>.csv, Uy/<step>.csv and FGlob.csv, the
layout of data/full_data_displacement, which `--like` names. The points are those
of that dataset, and the force is copied from it. Load step 0 is image `--first`.

    uv run --project scripts/dic scripts/dic/correlate.py \\
        --job <Job.m2inp> --images <folder> \\
        --name 'vonMises_linear_noiseless_{:02d}_0.tiff' \\
        --first 2 --like data/full_data_displacement --output data/image_clean

Images of `images.py`:

    uv run --project scripts/dic scripts/dic/correlate.py --images <folder> \\
        --job data/full_data.m2inp --like <folder>/exact --output data/riley_noise1 \\
        --noise 0.065 0.0255 1 --unloaded 10 data/riley_noise1_unloaded

`--noise A B SEED` adds noise to every image, the reference included, independent
between images and pixels, with variance A + B * grey level, before rounding to 8 bits.
`--unloaded N FOLDER` also correlates N more images of the undeformed specimen, each
with its own noise, for `--unloaded FOLDER` of the command line.
"""

import argparse
import time
from pathlib import Path

import numpy as np

from camera import record
from dic import Job, Points, correlate, read_image


def write_grid(path: Path, grid: np.ndarray) -> None:
    np.savetxt(path, np.where(np.isnan(grid), "", grid), delimiter=",", fmt="%s")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--job",
        type=Path,
        required=True,
        help="MatchID job file, or folder of images.py for a CalculiX model",
    )
    parser.add_argument("--images", type=Path, required=True)
    parser.add_argument(
        "--name", default="{:02d}.tiff", help="format of the image names"
    )
    parser.add_argument("--like", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reference", type=int, default=0)
    parser.add_argument(
        "--first", type=int, default=1, help="[default: 1]; 2 for the MatchID images"
    )
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--noise", type=float, nargs=3, metavar=("A", "B", "SEED"))
    parser.add_argument(
        "--vibration",
        type=float,
        default=0.0,
        help="random motion of every image, standard deviation in pixels; needs --noise",
    )
    parser.add_argument("--unloaded", nargs=2, metavar=("N", "FOLDER"))
    parser.add_argument("--batch", type=int, default=10, help="images per call")
    args = parser.parse_args()

    if args.unloaded and args.noise is None:
        parser.error("without --noise, unloaded images equal the reference")
    if args.vibration and args.noise is None:
        parser.error("--vibration takes its seed from --noise")
    job = Job.rendered(args.job) if args.job.is_dir() else Job.read(args.job)
    x_mm, y_mm = (
        np.genfromtxt(args.like / f"{n}.csv", delimiter=",") for n in ("X", "Y")
    )
    valid = np.isfinite(x_mm)
    # Whole columns may lie outside the specimen, so fit the line of the pitch.
    # The coordinates are those of the pixels, times the scale.
    rows, cols = np.nonzero(valid)
    x0 = np.median(x_mm[valid] / job.mm_per_pixel - job.step * cols)
    down = np.sign(np.polyfit(rows, y_mm[valid], 1)[0])
    y0 = np.median(y_mm[valid] / job.mm_per_pixel - down * job.step * rows)
    points = Points(
        np.rint(x0) + job.step * np.arange(x_mm.shape[1]),
        np.rint(y0) + down * job.step * np.arange(x_mm.shape[0]),
    )
    xy = [
        np.where(valid, g * job.mm_per_pixel, np.nan)
        for g in np.broadcast_arrays(points.x[None], points.y[:, None])
    ]
    for ours, theirs in zip(xy, (x_mm, y_mm)):
        if np.nanmax(abs(ours - theirs)) > 0.01 * job.mm_per_pixel:
            raise SystemExit("the points of --like are not on whole pixels")

    def image(path: Path, number: int) -> np.ndarray:
        grey = read_image(path)
        if grey.dtype == np.uint16:
            grey = grey / 256
        if args.noise is None:
            return record(grey)
        random = np.random.default_rng([int(args.noise[2]), number])
        return record(grey, args.noise[:2], random, args.vibration)

    names = []
    while (args.images / args.name.format(args.first + len(names))).exists():
        names.append(args.images / args.name.format(args.first + len(names)))
    reference = image(args.images / args.name.format(args.reference), args.reference)

    def prepare(folder: Path) -> None:
        for name in ("Ux", "Uy"):
            (folder / name).mkdir(parents=True, exist_ok=True)
        write_grid(folder / "X.csv", xy[0])
        write_grid(folder / "Y.csv", xy[1])

    def measure(images: list[np.ndarray], folder: Path, first: int) -> int:
        found = correlate(job, points, reference, images, args.threads)
        missing = 0
        for name, values in zip(("Ux", "Uy"), found):
            for t, grid in enumerate(values, start=first):
                grid = np.where(valid, grid * job.mm_per_pixel, np.nan)
                missing += np.isnan(grid[valid]).sum()
                write_grid(folder / name / f"{t}.csv", grid)
        return missing

    prepare(args.output)
    force = (args.like / "FGlob.csv").read_text()
    if len(force.split()) != len(names):
        raise SystemExit(f"{len(names)} images but {len(force.split())} forces")
    (args.output / "FGlob.csv").write_text(force)

    start, missing = time.monotonic(), 0
    for low in range(0, len(names), args.batch):
        batch = enumerate(names[low : low + args.batch], start=low + args.first)
        images = [image(name, number) for number, name in batch]
        missing += measure(images, args.output, low)
        print(f"{low + len(images)} of {len(names)} images", flush=True)
    seconds = time.monotonic() - start
    print(f"{valid.sum()} points, {len(names)} load steps, {seconds:.0f} s")
    if args.unloaded:
        count, folder = int(args.unloaded[0]), Path(args.unloaded[1])
        path = args.images / args.name.format(args.reference)
        prepare(folder)
        # Numbers which no loaded image has, so that the noise is new.
        images = [image(path, 1_000_000 + n) for n in range(count)]
        missing += measure(images, folder, 0)
    if missing:
        raise SystemExit(f"{missing} displacements not found; the dataset is unusable")


if __name__ == "__main__":
    main()
