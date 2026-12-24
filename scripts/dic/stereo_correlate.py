"""Displacements in three dimensions from the images of `stereo_images.py`.

    uv run --project scripts/dic scripts/dic/stereo_correlate.py \\
        --images data/hole_notches_stereo --output data/hole_notches_stereo_noise1 \\
        --noise 0.065 0.0255 1 --unloaded 10 data/hole_notches_stereo_noise1_unloaded

Calibrates from the images of the target (`--calibration exact` takes the true one),
correlates, turns the result into the axes of the specimen, and writes it on the points of
`<images>/exact`: X.csv, Y.csv, Ux/, Uy/ and FGlob.csv, which the Rust code reads, and
Uz/, positive towards the cameras, which it takes bending from. Prints the error against `exact/`.
The axes tilt with the sheet, see `stereo.level`, unless `--keep-tilt` is given.

`--noise A B SEED` adds camera noise as `correlate.py` does, also to the images of the
target. `--unloaded N FOLDER` measures N more pairs of the undeformed specimen.
"""

import argparse
import json
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_erosion

from camera import record
from correlate import write_grid
from dic import Job, read_image
from stereo import Marks, Target, calib, calibrate, correlate, level, on_grid

NAMES = "Ux", "Uy", "Uz"


def read_grids(folder: Path, steps: int) -> np.ndarray:
    return np.array(
        [
            [np.genfromtxt(folder / n / f"{t}.csv", delimiter=",") for n in NAMES]
            for t in range(steps)
        ]
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--images", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--calibration", choices=("target", "exact"), default="target")
    parser.add_argument("--noise", type=float, nargs=3, metavar=("A", "B", "SEED"))
    parser.add_argument(
        "--vibration",
        type=float,
        default=0.0,
        help="random motion of every image, standard deviation in pixels; needs --noise",
    )
    parser.add_argument("--unloaded", nargs=2, metavar=("N", "FOLDER"))
    parser.add_argument("--keep-tilt", action="store_true")
    parser.add_argument(
        "--max-displacement",
        type=int,
        default=Job.max_displacement,
        help="pixels; more than any point moves [default: %(default)s]",
    )
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument(
        "--leave-out",
        type=float,
        metavar="STEPS",
        help="leave out points of the grid farther than this from any which DIC found, "
        "instead of an extrapolation by at most 1.5 steps and an error beyond; 1.25 for "
        "narrow slots",
    )
    args = parser.parse_args()
    if args.unloaded and args.noise is None:
        parser.error("without --noise, unloaded images equal the reference")
    if args.vibration and args.noise is None:
        parser.error("--vibration takes its seed from --noise")

    exact = args.images / "exact"
    x, y = (np.genfromtxt(exact / f"{n}.csv", delimiter=",") for n in ("X", "Y"))
    force = (exact / "FGlob.csv").read_text()
    steps = len(force.split())
    setup = json.loads((args.images / "setup.json").read_text())
    job = replace(Job.rendered(args.images), max_displacement=args.max_displacement)
    target = Target.sized(setup.get("target", 1.0))
    marks = Marks(np.array(setup["marks_pixels"]), np.array(setup["marks_mm"]))

    def image(name: str, camera: int, number: int, kind: int) -> np.ndarray:
        """`kind` keeps the noise of specimen, target and unloaded images apart."""
        grey = read_image(args.images / f"{name}{camera}_{number:02d}.tiff") / 256
        if args.noise is None:
            return record(grey)
        # An unloaded image is the first one with new noise.
        random = np.random.default_rng([int(args.noise[2]), camera, kind, number])
        return record(grey, args.noise[:2], random, args.vibration)

    calibration = calib.loadtxt(args.images / "calibration_exact.csv")
    if args.calibration == "target":
        poses = len(list(args.images.glob("target0_*.tiff")))
        plates = [[image("target", c, n, 1) for n in range(poses)] for c in (0, 1)]
        start = time.monotonic()
        calibration, error, used = calibrate(np.array(plates), target, args.threads)
        print(
            f"calibration from {used} of {poses} poses, error {error:.4f} pixels RMS, "
            f"{time.monotonic() - start:.0f} s"
        )

    series = [[image("cam", c, t, 0) for t in range(steps + 1)] for c in (0, 1)]
    extra = int(args.unloaded[0]) if args.unloaded else 0
    for c in (0, 1):
        grey = read_image(args.images / f"cam{c}_00.tiff") / 256
        for n in range(extra):
            random = np.random.default_rng([int(args.noise[2]), c, 2, n])
            series[c].append(record(grey, args.noise[:2], random, args.vibration))
    images = np.array(series)
    start = time.monotonic()
    found = correlate(
        job, calibration, images[:, 0], images[:, 1:], marks, args.threads
    )
    middle = time.monotonic()
    pitch = job.step * job.mm_per_pixel
    measured = on_grid(found, x, y, pitch, args.leave_out)
    end = time.monotonic()
    pairs = images.shape[1]
    print(
        f"{np.isfinite(x).sum()} points, {pairs} pairs, {(middle - start) / pairs:.2f} s "
        f"per pair to correlate, {end - middle:.0f} s to resample"
    )
    lost = np.isfinite(x) & ~np.isfinite(measured).all((0, 1))
    for r, c in np.argwhere(lost):
        print(f"left out: row {r}, column {c}, x {x[r, c]:.3f}, y {y[r, c]:.3f} mm")
    x, y = (np.where(lost, np.nan, v) for v in (x, y))
    print(f"distance of the marks, measured / true: {found.marks_apart:.6f}")

    def write(folder: Path, values: np.ndarray) -> None:
        if not args.keep_tilt:
            values = level(x, y, values)
        for name in NAMES:
            (folder / name).mkdir(parents=True, exist_ok=True)
        write_grid(folder / "X.csv", x)
        write_grid(folder / "Y.csv", y)
        for t, grids in enumerate(values):
            for name, grid in zip(NAMES, grids):
                write_grid(folder / name / f"{t}.csv", grid)

    write(args.output, measured[:steps])
    (args.output / "FGlob.csv").write_text(force)
    calib.savetxt(calibration, args.output / "calibration.csv")
    if args.unloaded:
        write(Path(args.unloaded[1]), measured[steps:])

    # As in compare.py: edge points have a neighbour outside the specimen.
    inside = binary_erosion(np.isfinite(x), np.ones((3, 3)))
    edge = np.isfinite(x) & ~inside
    error = (measured[:steps] - read_grids(exact, steps)) / job.mm_per_pixel
    print(
        "| pixels | interior bias | RMS | max | edge RMS | max |\n" + "|---" * 6 + "|"
    )
    for name, e in zip(NAMES, np.moveaxis(error, 1, 0)):
        a, b = e[:, inside], e[:, edge]
        print(
            f"| {name} | {a.mean():+.5f} | {np.sqrt((a**2).mean()):.4f} | "
            f"{np.abs(a).max():.3f} | {np.sqrt((b**2).mean()):.4f} | {np.abs(b).max():.3f} |"
        )


if __name__ == "__main__":
    main()
