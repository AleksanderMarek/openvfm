"""Displacements in three dimensions of the measured DC04 tests, from their raw images only.

    uv run --project scripts/dic scripts/dic/dc04_displacements.py copy --raw RAW --images data/dc04_images [NAME...]
    uv run --project scripts/dic scripts/dic/dc04_displacements.py measure --images data/dc04_images --output data/dc04_dic [NAME...]

`copy` takes the load steps of Table 7 of the 2020 paper, twelve unloaded pairs, the job file
and the force file from the folders of the experiments. RAW is only read. `measure` writes

- OUTPUT/NAME: X.csv, Y.csv, Ux/, Uy/, Uz/ and FGlob.csv, which the Rust code reads, and
  `steps.csv` with the number of the load step and of the image;
- OUTPUT/NAME_unloaded: the same for images before loading, without force;
- OUTPUT/NAME.json: epipolar error, size of the specimen, noise.

Unlike `dc04_stereo.py` nothing comes from files which somebody processed before:

- **Image and force** share a row of `Image.csv`. Load step k of the paper is image
  k + offset - 2, with the image offset of its Table 7.
- **Axes** come from the two notches in the reference image of the first camera: circles are
  fitted to their edges, x runs from the left centre to the right one and y **down the
  image**. The origin is midway. z points to the cameras.
- **Points**: the regular grid of the simulated tests, `PITCH` apart and 17.6 mm high, between
  the notches of the drawing. pyvale's points are interpolated to it as `stereo.on_grid`
  does. The JSON file has the measured size of the notches beside the drawing.
- **The calibration is that of the job file and is never changed.**
"""

import argparse
import json
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from correlate import write_grid
from dc04_stereo import read_job
from dic import Job, dic, read_image
from stereo import PARTIAL_SUBSET, Found, Marks, level, on_grid, specimen_axes

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "export_data"))

NAMES = "Ux", "Uy", "Uz"
# Folder of the raw images and image offset of Table 7.
RAW = {
    "DN-30-1": ("DN testing_09_05_2018/DN 4_1", 20),
    "DN-30-2": ("DN testing 22_05_2018/DN 4_2", 17),
    "DN-30-3": ("DN testing_25_06_2018/DN 4_3", 11),
    "DN-45-1": ("DB testing_05_04_2018/DN 3_1", 20),
    "DN-45-2": ("DB testing_05_04_2018/DN 3_2", 20),
    "DN-45-3": ("DN testing_09_05_2018/DN 3_3", 21),
    "DN-45-4": ("DN testing_25_06_2018/DN 3_4", 15),
    "DN-60-1": ("DN testing_09_05_2018/DN 5_1", 21),
    "DN-60-2": ("DN testing 22_05_2018/DN 5_2", 12),
    "DN-60-3": ("DN testing_25_06_2018/DN 5_3", 11),
}
UNLOADED = range(1, 9)  # image 0 is the reference
SUBSET, STEP = 21, 8  # pixels, as for the simulated tests
REACH = 2.5  # steps, of the extrapolation at edges; farther points are left out
PITCH = 0.1618705  # mm, the grid of the simulated stereo DIC
HEIGHT = 17.6  # mm, of the region
RADIUS, WIDTH = 11.0, 45.0  # mm, nominal


def load_steps() -> dict[str, list[int]]:
    from dc04 import TABLE_7

    return {name: sorted(set(steps)) for name, steps in TABLE_7.items()}


def copy(raw: Path, images: Path, name: str) -> None:
    folder, offset = RAW[name]
    target = images / name
    target.mkdir(parents=True, exist_ok=True)
    for file in ("Job.m3inp", "Image.csv"):
        shutil.copy2(raw / folder / file, target / file)
    wanted = [0, *UNLOADED, *(k + offset - 2 for k in load_steps()[name])]
    for number in wanted:
        for camera in (0, 1):
            file = f"Image_{number:04d}_{camera}.tiff"
            if not (target / file).exists():
                shutil.copy2(raw / folder / file, target / file)
    print(f"{name}: {len(wanted)} pairs", flush=True)


def forces(file: Path) -> dict[int, float]:
    """Force in N by the number of the image, as recorded."""
    out = {}
    for line in file.read_text().splitlines()[1:]:
        path, _, _, force = line.split(";")[:4]
        out[int(path.rsplit("Image_", 1)[1].split("_")[0])] = float(force)
    return out


def notch(image: np.ndarray, guess: tuple[float, float, float]) -> tuple[np.ndarray, float]:
    """Centre x, y and radius in pixels of the circle through the front edge of a notch, and
    the RMS distance of the edge from it. The guess may be off by 25 pixels.

    A camera which looks at an angle also sees the wall of the notch, up to 10 pixels wide in
    DN-30-2, painted but without speckles. So the edge is where speckles begin: where, along
    an arc, the scatter of the grey level reaches half of that inside the specimen."""
    left = guess[0] < image.shape[1] / 2
    grey = gaussian_filter(image.astype(float), 0.7)
    distances = np.arange(-40, 60, 0.5)
    fit = np.array(guess, float)
    for _ in range(4):
        edge = []
        for middle in np.arange(-76, 77, 8):
            angles = (0 if left else np.pi) + np.radians(np.linspace(middle - 4, middle + 4, 90))
            along = fit[2] + distances[:, None]
            cols, rows = fit[0] + along * np.cos(angles), fit[1] + along * np.sin(angles)
            if cols.min() < 2 or cols.max() > image.shape[1] - 3:
                continue
            scatter = map_coordinates(grey, [rows, cols], order=1, mode="nearest").std(1)
            scatter = gaussian_filter(scatter, 2)
            inside = np.median(scatter[-60:])
            # Outwards from the inside, so that dirt in the notch does not count.
            below = np.flatnonzero(scatter < 0.5 * inside)
            if len(below):
                r = fit[2] + distances[below[-1]]
                a = angles.mean()
                edge.append((fit[0] + r * np.cos(a), fit[1] + r * np.sin(a)))
        edge = np.array(edge)

        def residual(p: np.ndarray) -> np.ndarray:
            return np.hypot(edge[:, 0] - p[0], edge[:, 1] - p[1]) - p[2]

        fit = least_squares(residual, fit, loss="soft_l1", f_scale=1.0).x
    return fit, float(np.sqrt(np.mean(residual(fit) ** 2)))


def region(shape: tuple[int, int], circles: list[np.ndarray], size: float) -> np.ndarray:
    """Pixels of the specimen between the notches, 1.5 mm beyond the region on each side."""
    (xl, yl, rl), (xr, yr, rr) = circles
    rows, cols = np.mgrid[: shape[0], : shape[1]]
    # Along and across the line from centre to centre.
    along = np.array([xr - xl, yr - yl]) / np.hypot(xr - xl, yr - yl)
    middle = (xl + xr) / 2, (yl + yr) / 2
    x = (cols - middle[0]) * along[0] + (rows - middle[1]) * along[1]
    y = -(cols - middle[0]) * along[1] + (rows - middle[1]) * along[0]
    half = np.hypot(xr - xl, yr - yl) / 2
    inside = (np.abs(y) < (HEIGHT / 2 + 1.5) / size) & (np.abs(x) < half - 6)
    for cx, cy, r in circles:
        inside &= np.hypot(cols - cx, rows - cy) > r
    inside[:12], inside[-12:], inside[:, :12], inside[:, -12:] = False, False, False, False
    return inside


def grid() -> tuple[np.ndarray, np.ndarray]:
    """Regular points between the notches of the drawing; y increases along the rows."""
    lines = [
        (np.arange(n) - (n - 1) / 2) * PITCH
        for n in (int(2 * 16.2 / PITCH), int(HEIGHT / PITCH) + 1)
    ]
    x, y = np.meshgrid(*lines)
    inside = np.hypot(np.abs(x) - WIDTH / 2, y) > RADIUS
    return np.where(inside, x, np.nan), np.where(inside, y, np.nan)


def measure(images: Path, output: Path, threads: int, name: str) -> dict:
    folder, offset = images / name, RAW[name][1]
    calibration, circles = read_job(folder / "Job.m3inp")
    if len(circles) < 2:  # the job of DN-30-1 has none
        circles = ((71, 996, 548), (2313, 1012, 548))

    def image(number: int, camera: int) -> np.ndarray:
        return read_image(folder / f"Image_{number:04d}_{camera}.tiff")

    reference = [np.ascontiguousarray(image(0, c)) for c in (0, 1)]
    fitted = [notch(reference[0], c) for c in sorted(circles)[:: len(circles) - 1]]
    found_circles = [f[0] for f in fitted]
    apart = np.hypot(*(found_circles[1][:2] - found_circles[0][:2]))
    size = WIDTH / apart  # nominal mm per pixel, for the mask only
    drawn = [np.array([*c[:2], RADIUS / size]) for c in found_circles]
    mask = region(reference[0].shape, drawn, size)
    steps = load_steps()[name]
    pairs = [*UNLOADED, *(k + offset - 2 for k in steps)]
    middle = (found_circles[0][:2] + found_circles[1][:2]) / 2

    start = time.monotonic()
    run = partial(
        dic.calculate_3d,
        reference=reference,
        deformed=[np.stack([image(n, c) for n in pairs]) for c in (0, 1)],
        calibration=calibration,
        roi_mask=np.ascontiguousarray(mask),
        num_threads=threads,
        output_results=False,
        print_level=0,
        **Job(size, (0, 0), subset=SUBSET, step=STEP, iterations=30, max_displacement=500).settings()
        | {
            "partial_subset": PARTIAL_SUBSET,
            "epi_search_distance": 250,
            "epi_distance_threshold": 10,
        },
    )
    # The first match between the cameras can fail at a point; the seed changes nothing else.
    for shift in ((0, 0), (0, 150), (0, -150), (200, 0), (-200, 0), (100, 100)):
        seed = tuple(int(v + d) for v, d in zip(middle, shift))
        try:
            result = run(seed=[seed]).stereo
            break
        except RuntimeError as error:
            print(f"{name}: seed {seed}: {str(error).splitlines()[0]}", flush=True)
    else:
        raise SystemExit(f"{name}: no seed works")
    seconds = time.monotonic() - start
    positions = np.stack([result.x_mm, result.y_mm, result.z_mm], -1)
    if len(positions) != len(pairs) + 1:
        raise SystemExit(f"{name}: a pair of images equals the reference pair")
    ok = np.asarray(result.converged, bool) & np.isfinite(positions).all(-1)
    epipolar = np.where(ok, np.abs(result.epi_dist_px), np.nan).reshape(len(positions), -1)
    positions[~ok] = np.nan
    positions = positions.reshape(len(positions), -1, 3)[:, ok[0].ravel()]

    # Axes from the centres of the notches. Their true distance is not assumed.
    marks = Marks(np.array([c[:2] for c in found_circles]), np.array([[0.0, 0], [1.0, 0]]))
    origin, axes, width = specimen_axes(positions[0], calibration.cam0, marks)
    positions = (positions - origin) @ axes.T
    positions[..., 0] -= width / 2
    found = Found(positions[0], positions[1:] - positions[0], 1.0)
    radii = tuple(float(c[2] * width / apart) for c in found_circles)
    x, y = grid()
    output.mkdir(parents=True, exist_ok=True)
    lost = int((~np.isfinite(found.displacements).all((0, 2))).sum())
    np.savez_compressed(
        output / f"{name}.npz", points=found.points, displacements=found.displacements
    )
    kept = np.isfinite(found.displacements).all((0, 2))
    wanted = np.isfinite(x)
    away = cKDTree(found.points[kept, :2]).query(np.c_[x[wanted], y[wanted]])[0] / PITCH
    values = on_grid(found, x, y, PITCH, REACH)
    x, y = (np.where(np.isfinite(values).all((0, 1)), v, np.nan) for v in (x, y))
    values = level(x, y, values)

    force = forces(folder / "Image.csv")

    def write(target: Path, grids: np.ndarray, rows: list[tuple[int, int]]) -> None:
        for part in NAMES:
            (target / part).mkdir(parents=True, exist_ok=True)
        write_grid(target / "X.csv", x)
        write_grid(target / "Y.csv", y)
        for t, step in enumerate(grids):
            for part, grid_values in zip(NAMES, step):
                write_grid(target / part / f"{t}.csv", grid_values)
        table = "".join(f"{k},{n}\n" for k, n in rows)
        (target / "steps.csv").write_text("step,image\n" + table)

    free = len(UNLOADED)
    write(output / f"{name}_unloaded", values[:free], [(0, n) for n in UNLOADED])
    write(output / name, values[free:], list(zip(steps, pairs[free:])))
    (output / name / "FGlob.csv").write_text(
        "".join(f"{force[n]}\n" for n in pairs[free:])
    )
    noise = values[:free] - np.nanmean(values[:free], (2, 3), keepdims=True)
    report = {
        "name": name,
        "epipolar_px": float(np.nanmedian(epipolar)),
        "epipolar_px_by_pair": [float(v) for v in np.nanpercentile(np.nanmedian(epipolar, 1), [0, 100])],
        "width_mm": float(width),
        "radii_mm": radii,
        "edge_from_circle_px": [f[1] for f in fitted],
        "circles_px": [c.tolist() for c in found_circles],
        "mm_per_pixel": float(width / apart),
        "initial_shape_rms_mm": float(found.points[:, 2].std()),
        "points_dic": int(ok[0].sum()),
        "lost_in_some_step": lost,
        "points_grid": int(np.isfinite(x).sum()),
        "extrapolated_beyond_1_5_steps": int(((away > 1.5) & (away <= REACH)).sum()),
        "left_out": int((away > REACH).sum()),
        "load_steps": len(steps),
        "unloaded_rms_um": [float(1e3 * np.sqrt(np.nanmean(noise[:, i] ** 2))) for i in range(3)],
        "seconds": seconds,
    }
    (output / f"{name}.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report), flush=True)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("task", choices=("copy", "measure"))
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--images", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--threads", type=int, default=6)
    parser.add_argument("--jobs", type=int, default=4, help="tests at the same time")
    parser.add_argument("names", nargs="*", default=list(RAW), metavar="NAME")
    args = parser.parse_args()
    if unknown := set(args.names) - set(RAW):
        parser.error(f"unknown: {', '.join(sorted(unknown))}")
    if args.task == "copy":
        for name in args.names:
            copy(args.raw, args.images, name)
        return
    with ProcessPoolExecutor(args.jobs) as pool:
        list(pool.map(partial(measure, args.images, args.output, args.threads), args.names))


if __name__ == "__main__":
    main()
