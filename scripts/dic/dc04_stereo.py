"""Displacements in three dimensions of the measured DC04 tests, from their raw images.

    uv run --project scripts/dic scripts/dic/dc04_stereo.py \\
        --raw data/raw_experiments --tests data/dc04 --output data/dc04_w [NAME...]

MatchID exported only the displacements in the plane. This correlates the same images again
with pyvale for the one out of it, which `src/strain/bending.rs` needs. For each NAME it writes

- OUTPUT/NAME: X.csv, Y.csv, Ux/, Uy/ and Uz/ at every load step of the test, or at the
  images on both sides of a step which has none, and `steps.csv` with the number of the
  load step and of the image;
- OUTPUT/NAME_unloaded: the same for images taken before loading;
- OUTPUT/NAME.json: epipolar error, how the axes were found, and how well they agree.

Axes: x to the right, **y down the image**, z towards the cameras, with the origin of
TESTS/NAME, so that X and Y are those of the prepared data. In its files the first row has
the largest Y, so they show the specimen upside down. Strain alone hardly tells, because
the specimen is symmetric; the displacements do, which are compared for every test. The
axes tilt with the sheet, see `stereo.level`.

The matched points are kept in OUTPUT/NAME.npz, and `--again` starts from them.

**The calibration is that of the job file and is never changed.** If it is off, the
epipolar error says so.
"""

import argparse
import json
import re
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import least_squares

from correlate import write_grid
from dic import dic, read_image
from stereo import calib, level

NAMES = "Ux", "Uy", "Uz"


@dataclass(frozen=True)
class Raw:
    folder: str
    offset: int  # load step k is image k + offset - 2
    # Centre x, y and radius in pixels, if the job file has none.
    circles: tuple[tuple[int, int, int], ...] = ()


TESTS = {
    "DN-30-1": Raw(
        "DN testing_09_05_2018/DN 4_1", 20, ((71, 996, 548), (2313, 1012, 548))
    ),
    "DN-30-2": Raw("DN testing 22_05_2018/DN 4_2", 17),
    "DN-45-3": Raw("DN testing_09_05_2018/DN 3_3", 21),
    "DN-45-4": Raw("DN testing_25_06_2018/DN 3_4", 15),
    "DN-60-1": Raw("DN testing_09_05_2018/DN 5_1", 21),
    "DN-60-2": Raw("DN testing 22_05_2018/DN 5_2", 12),
}
SUBSET, STEP = 25, 16  # pixels
UNLOADED = 2, 5, 8, 10  # images; 0 is the reference
MARGIN = 1.0  # of the correlated region beyond the points of the test, mm


def read_job(
    file: Path,
) -> tuple[calib.Calib, tuple[tuple[int, int, int], ...]]:
    """Calibration and circles of a MatchID stereo job of 2018."""
    keys, circles = {}, []
    for line in file.read_text(errors="replace").splitlines():
        if not (found := re.match(r"<(.+?)>=<(.*)>", line.strip())):
            continue
        key, value = found.groups()
        if key == "Shape":
            parts = value.split(";")
            if parts[0] == "1":
                circles.append(tuple(int(v) for v in parts[2:5]))
        else:
            keys[key] = value
    cameras = []
    for camera in (0, 1):
        numbers = [float(v) for v in keys[f"Camera${camera}$intrinsic"].split(";")]
        fx, fy, fs, k1, k2, k3, p1, p2, cx, cy = numbers
        lens = np.array([k1, k2, p1, p2, k3])
        cameras.append(calib.CamIntrinsics(fx, fy, fs, cx, cy, lens))
    outer = np.array([float(v) for v in keys["Extrinsic$parameters"].split(";")])
    return calib.Calib(*cameras, outer[:3], outer[3:]), tuple(circles)


def images_for(steps: np.ndarray, offset: int, numbers: list[int]) -> list[int]:
    """The images of load steps, or those on both sides of a missing one."""
    have, use = np.array(numbers), set()
    for image in steps + offset - 2:
        use |= {int(have[have <= image].max()), int(have[have >= image].min())}
    return sorted(use)


def mask(shape: tuple[int, int], circles: tuple, half_height: int = 800) -> np.ndarray:
    """Between the two notches, whose sides are straight above and below them."""
    left, right = sorted(circles)[:: len(circles) - 1]
    middle = (left[1] + right[1]) / 2
    rows, cols = np.mgrid[: shape[0], : shape[1]]
    inside = (cols > max(left[0] + 25, 15)) & (cols < min(right[0] - 25, shape[1] - 15))
    inside &= (rows > max(middle - half_height, 15)) & (
        rows < min(middle + half_height, shape[0] - 15)
    )
    for x, y, radius in (left, right):
        inside &= (cols - x) ** 2 + (rows - y) ** 2 > (radius + 4) ** 2
    return inside


def specimen_axes(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Centre, and rows x (right), y (down) and z (towards the cameras), of the plane
    through points in the frame of the first camera, which has y down and z away."""
    centre = points.mean(0)
    normal = np.linalg.svd(points - centre, full_matrices=False)[2][2]
    normal *= -np.sign(normal[2])
    x = np.array([1.0, 0, 0]) - normal[0] * normal
    x /= np.linalg.norm(x)
    return centre, np.stack([x, np.cross(x, normal), normal])


def gradient(points: np.ndarray, values: np.ndarray, width: float = 0.75) -> np.ndarray:
    """d values_i / d x_j by planes with Gaussian weights, for the checks of the axes."""
    from scipy.spatial import cKDTree

    distance, near = cKDTree(points).query(points, k=40)
    away = points[near] - points[:, None]
    terms = np.concatenate([np.ones((*near.shape, 1)), away], 2)
    weights = np.exp(-0.5 * (distance / width) ** 2)
    left = np.einsum("nki,nk,nkj->nij", terms, weights, terms)
    right = np.einsum("nki,nk,nkj->nij", terms, weights, values[near])
    return np.linalg.solve(left, right)[:, 1:].transpose(0, 2, 1)


def read(file: Path) -> np.ndarray:
    return np.genfromtxt(file, delimiter=",")


def read_steps(folder: Path) -> tuple[np.ndarray, np.ndarray]:
    """Numbers of the load steps, and which of them the prepared data have."""
    table = np.genfromtxt(folder / "steps.csv", delimiter=",", names=True)
    return table["step"].astype(int), table["prepared"] == 1


def row_angle(x: np.ndarray, y: np.ndarray) -> float:
    """Direction of the rows of a grid, which are rows of pixels of the first camera."""
    return np.arctan2(np.nansum(np.diff(y, axis=1)), np.nansum(np.diff(x, axis=1)))


def turn(angle: float) -> np.ndarray:
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s], [s, c]])


def narrowest(points: np.ndarray, band: float = 0.4) -> np.ndarray:
    """Centre of the narrowest row of a sheet between two notches."""
    rows = np.arange(points[:, 1].min() + 2, points[:, 1].max() - 2, band)
    near = [points[abs(points[:, 1] - row) < band, 0] for row in rows]
    width = np.array([np.ptp(v) for v in near])
    low = width < width.min() + 3
    a, b, _ = np.polyfit(rows[low], width[low], 2)
    middle = -b / 2 / a
    row = points[abs(points[:, 1] - middle) < band, 0]
    return np.array([(row.min() + row.max()) / 2, middle])


def register(
    points: np.ndarray, moved: np.ndarray, folder: Path, step: int
) -> tuple[np.ndarray, dict]:
    """Where the origin of the prepared data lies in the axes of `points`, which must have
    the same directions: first the narrowest rows on top of each other, then the shift
    with which F22 and the shear strain agree best at one load step."""
    x, y = read(folder / "X.csv"), read(folder / "Y.csv")
    index = int(np.flatnonzero(read_steps(folder)[0] == step)[0])
    f = {c: read(folder / f"F/{c}/{index}.csv") for c in ("c12", "c21", "c22")}
    wanted = np.isfinite(x) & np.isfinite(f["c22"])
    places = np.c_[x[wanted], y[wanted]]
    theirs = np.c_[f["c22"][wanted] - 1, (f["c12"] + f["c21"])[wanted]]
    g = gradient(points, moved)
    ours = np.c_[g[:, 1, 1], g[:, 0, 1] + g[:, 1, 0]]
    field = LinearNDInterpolator(points, ours)
    start = narrowest(points) - narrowest(places)
    sample = np.random.default_rng(1).permutation(len(places))[:4000]
    fit = least_squares(
        lambda shift: np.nan_to_num(field(places[sample] + shift) - theirs[sample]).ravel(),
        start,
        loss="soft_l1",
        f_scale=1e-3,
        x_scale=0.1,
    )
    found = field(places + fit.x)
    ok = np.isfinite(found).all(1)
    a, b = theirs[ok].T, found[ok].T
    return fit.x, {
        "step": step,
        "shift_beyond_narrowest_rows_mm": (fit.x - start).tolist(),
        "covered": float(ok.mean()),
        "correlation_F22_shear": [np.corrcoef(p, q)[0, 1] for p, q in zip(a, b)],
        "slope_F22_shear": [np.polyfit(p, q, 1)[0] for p, q in zip(a, b)],
        "rms_difference_F22_shear": np.sqrt(((a - b) ** 2).mean(1)).tolist(),
    }


def match(
    folder: Path, pairs: list[int], calibration: calib.Calib, circles: tuple, threads: int
) -> dict[str, np.ndarray]:
    """Positions in the frame of the first camera, NaN where the match failed, and epipolar
    error in pixels, by pair and row and column of a grid; the first pair is the reference."""

    def image(number: int, camera: int) -> np.ndarray:
        return read_image(folder / f"Image_{number:04d}_{camera}.tiff")

    reference = [np.ascontiguousarray(image(0, c)) for c in (0, 1)]
    region = mask(reference[0].shape, circles)
    left, right = sorted(circles)[:: len(circles) - 1]
    seed = (left[0] + right[0]) // 2, (left[1] + right[1]) // 2
    start = time.monotonic()
    result = dic.calculate_3d(
        reference=reference,
        deformed=[np.stack([image(n, c) for n in pairs]) for c in (0, 1)],
        calibration=calibration,
        roi_mask=np.ascontiguousarray(region),
        seed=[seed],
        num_threads=threads,
        output_results=False,
        layout="MATRIX",
        print_level=0,
        subset_size=SUBSET,
        subset_step=STEP,
        shape_function="QUAD",
        max_iterations=30,
        precision=1e-3,
        threshold=0.9,
        max_displacement=500,
        epi_search_distance=250,  # the shift between cameras is up to 116 pixels
        epi_distance_threshold=10,  # as in the job files
        image_filter_kernel=5,
        image_filter_sigma=1.0,
        partial_subset=0.7,
    ).stereo
    positions = np.stack([result.x_mm, result.y_mm, result.z_mm], -1)
    if len(positions) != len(pairs) + 1:
        raise SystemExit(f"{folder}: a pair of images is the same as the reference pair")
    found = np.asarray(result.converged, bool) & np.isfinite(positions).all(-1)
    positions[~found] = np.nan
    return {
        "positions": positions,
        "epipolar": np.where(found, np.abs(result.epi_dist_px), np.nan),
        "pairs": np.array(pairs),
        "seconds": np.array(time.monotonic() - start),
    }


def against_matchid(
    points: np.ndarray, moves: np.ndarray, folder: Path, step: int
) -> dict[str, list[float]]:
    """Displacements `moves` of the same images by MatchID, along x and y: mean of both,
    and RMS difference after a shift, a turn and a stretch, in mm."""
    x, y = read(folder / "X.csv"), read(folder / "Y.csv")
    index = int(np.flatnonzero(read_steps(folder)[0] == step)[0])
    wanted = np.isfinite(x)
    places = np.c_[x[wanted], y[wanted]]
    theirs = np.c_[[read(folder / f"{n}/{index}.csv")[wanted] for n in ("Ux", "Uy")]].T
    ours = LinearNDInterpolator(points, moves)(places)
    ok = np.isfinite(ours).all(1)
    difference = (ours - theirs)[ok]
    plane = np.c_[np.ones(ok.sum()), places[ok]]
    rest = difference - plane @ np.linalg.lstsq(plane, difference, rcond=None)[0]
    return {
        "mean_displacement_mm": ours[ok].mean(0).tolist(),
        "mean_displacement_MatchID_mm": theirs[ok].mean(0).tolist(),
        "rms_difference_mm": np.sqrt((rest**2).mean(0)).tolist(),
    }


def measure(
    name: str, raw: Path, tests: Path, output: Path, threads: int, again: bool
) -> None:
    test = TESTS[name]
    folder = raw / test.folder
    calibration, circles = read_job(folder / "Job.m3inp")
    circles = circles if len(circles) >= 2 else test.circles
    numbers = sorted(
        set.intersection(
            *({int(p.name[6:10]) for p in folder.glob(f"*_{c}.tiff")} for c in (0, 1))
        )
    )
    # The steps of the routes `prepared`, `raw` and `quadratic`.
    steps, prepared = read_steps(tests / f"{name}_displacement")
    steps = steps[prepared]
    chosen = images_for(steps, test.offset, numbers)
    pairs = [*UNLOADED, *chosen]
    output.mkdir(parents=True, exist_ok=True)
    store = output / f"{name}.npz"
    if not again:
        matched = match(folder, pairs, calibration, circles, threads)
        np.savez_compressed(store, **matched)
    matched = np.load(store)
    if matched["pairs"].tolist() != pairs:
        raise SystemExit(f"{store} has other images: leave --again out")
    positions, distance = matched["positions"], matched["epipolar"]
    found = np.isfinite(positions).all(-1)
    kept = found.all(0)
    epipolar = np.nanmedian(distance.reshape(len(distance), -1), 1)

    centre, axes = specimen_axes(positions[0][kept])
    # MatchID's axes in the plane: its grid has the same rows of pixels.
    whole = np.where(kept[..., None], positions[0] - centre, np.nan) @ axes.T
    theirs = [read(tests / name / f"{n}.csv") for n in "XY"]
    angle = row_angle(*theirs) - row_angle(whole[..., 0], whole[..., 1])
    axes[:2] = turn(angle) @ axes[:2]
    placed = (positions[:, kept] - centre) @ axes.T
    flat, moves = placed[0], placed[1:] - placed[0]
    both = level(flat[:, 0], flat[:, 1], moves.transpose(0, 2, 1))
    last = int(steps[-1])
    at = chosen.index(last + test.offset - 2) + len(UNLOADED)
    shift, facts = register(flat[:, :2], both[at, :2].T, tests / name, last)
    points = flat[:, :2] - shift
    facts["turn_from_the_image_degrees"] = float(np.degrees(angle))
    raw_test = tests / f"{name}_displacement"
    compared = against_matchid(points, both[at, :2].T, raw_test, last)
    # A symmetric specimen looks much the same in a mirror, so compare with that.
    for direction, mirror in (("x", [-1, 1]), ("y", [1, -1])):
        _, other = register(
            flat[:, :2] * mirror, both[at, :2].T * mirror, tests / name, last
        )
        key = "rms_difference_F22_shear"
        facts[f"{key}_if_{direction}_is_mirrored"] = other[key]

    # Only where the test has points.
    x, y = (read(tests / f"{name}_displacement/{n}.csv") for n in "XY")
    inside = np.ones(len(points), bool)
    for own, theirs in ((points[:, 0], x), (points[:, 1], y)):
        inside &= (own > np.nanmin(theirs) - MARGIN) & (own < np.nanmax(theirs) + MARGIN)
    spot = np.argwhere(kept)[inside]
    first, end = spot.min(0), spot.max(0) + 1

    def grid(values: np.ndarray) -> np.ndarray:
        out = np.full(kept.shape, np.nan)
        out[tuple(spot.T)] = values[inside]
        return out[first[0] : end[0], first[1] : end[1]]

    def write(target: Path, chosen: range, labels: list[tuple[int, int]]) -> None:
        for part in NAMES:
            (target / part).mkdir(parents=True, exist_ok=True)
        write_grid(target / "X.csv", grid(points[:, 0]))
        write_grid(target / "Y.csv", grid(points[:, 1]))
        for t, pair in enumerate(chosen):
            for part, values in zip(NAMES, both[pair]):
                write_grid(target / part / f"{t}.csv", grid(values))
        rows = "".join(f"{a},{b}\n" for a, b in labels)
        (target / "steps.csv").write_text("step,image\n" + rows)

    free = len(UNLOADED)
    write(
        output / name,
        range(free, len(pairs)),
        [(n - test.offset + 2, n) for n in chosen],
    )
    write(output / f"{name}_unloaded", range(free), [(-1, n) for n in UNLOADED])
    missing = [int(k) for k in steps if k + test.offset - 2 not in chosen]
    report = {
        "epipolar_error_px": float(np.median(epipolar)),
        "epipolar_error_px_range": [float(epipolar.min()), float(epipolar.max())],
        "points": int(inside.sum()),
        "matched_in_some_images_only": int((found.any(0) & ~kept).sum()),
        "initial_shape_rms_mm": float(flat[:, 2].std()),
        "load_steps": len(steps),
        "steps_without_image": missing,
        "axes": facts,
        "against_MatchID": compared,
        "seconds": float(matched["seconds"]),
    }
    (output / f"{name}.json").write_text(json.dumps(report, indent=1) + "\n")
    print(name, json.dumps(report), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--tests", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument(
        "--again", action="store_true", help="use the points matched before"
    )
    parser.add_argument("names", nargs="*", default=list(TESTS), metavar="NAME")
    args = parser.parse_args()
    if unknown := set(args.names) - set(TESTS):
        parser.error(f"no images of {', '.join(sorted(unknown))}")
    for name in args.names:
        measure(name, args.raw, args.tests, args.output, args.threads, args.again)


if __name__ == "__main__":
    main()
