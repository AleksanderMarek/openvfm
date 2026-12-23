"""Error of stereo DIC, and of 2D DIC, for a sheet with known motions and stretches.

    uv run --project scripts/dic scripts/dic/known_motions.py --output data/known_motions

Every motion is rendered for the two cameras of a stereo rig and for one camera
perpendicular to the sheet, for 2D DIC. Stereo runs with the exact calibration and with
one from images of a target. Prints the calibrations and tables of errors, and writes all
of it to <output>/errors.json.
"""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy.ndimage import correlate1d
from scipy.spatial.transform import Rotation

import dic
from camera import TYPICAL_NOISE, record
from dic import Job, Points
from render import speckle_pattern
from stereo import (
    Marks,
    Rig,
    Target,
    calibrate,
    correlate,
    on_grid,
    render,
    target_images,
)

SCALE = 0.02  # mm per pixel
STEP = 8  # pixels between points
THICKNESS = 1.5
POISSON = 0.5  # in-plane contraction and thinning of a plastic sheet
WIDTH_OF_FIT = 2.65  # points, standard deviation, as in the Rust code

# Written before the first full run. RMS over all motions at points at least 2 steps from
# the edge. 2D DIC scatters by 0.0014 pixels without and 0.009 with noise. Two cameras
# average that in the plane. Out of plane it grows by 1 / (sqrt(2) sin(10 degrees)) = 4.
# An error of the calibration of 1e-4 times a motion of 1 mm is 0.005 pixels.
# U, V, W in pixels, then strain.
EXPECTED = {
    ("exact", "clean"): (0.003, 0.003, 0.012, 5e-5),
    ("exact", "noise"): (0.009, 0.009, 0.045, 1.5e-4),
    ("estimated", "clean"): (0.01, 0.01, 0.04, 1.5e-4),
    ("estimated", "noise"): (0.013, 0.013, 0.06, 2e-4),
}


def motions(points: np.ndarray) -> dict[str, np.ndarray]:
    """Displacements (n, 3) in mm of points (n, 2) in mm about the centre of the sheet."""
    x, y = points.T
    flat = np.c_[points, np.zeros(len(points))]

    def shift(*mm: float) -> np.ndarray:
        return np.broadcast_to(np.array(mm, float), flat.shape)

    def tilt(axis: str, degrees: float) -> np.ndarray:
        return Rotation.from_euler(axis, degrees, degrees=True).apply(flat) - flat

    def stretched(u: np.ndarray, v: np.ndarray, area: np.ndarray) -> np.ndarray:
        """The surface moves back by half the change of thickness at constant volume."""
        return np.c_[u, v, -THICKNESS / 2 * (1 - 1 / area)]

    def uniform(e: float) -> np.ndarray:
        contraction = -POISSON * e
        area = np.full(len(x), (1 + e) * (1 + contraction))
        return stretched(contraction * x, e * y, area)

    def neck(e: float, length: float) -> np.ndarray:
        """Strain `e` at y = 0, which decays over `length`."""
        local = e / np.cosh(y / length) ** 2
        area = (1 + local) * (1 - POISSON * local)
        return stretched(-POISSON * local * x, e * length * np.tanh(y / length), area)

    return {
        "x +0.006 mm (0.3 px)": shift(0.006, 0, 0),
        "x +0.21 mm (10.5 px)": shift(0.21, 0, 0),
        "y +0.21 mm": shift(0, 0.21, 0),
        "z +0.05 mm": shift(0, 0, 0.05),
        "z +0.5 mm": shift(0, 0, 0.5),
        "z -1 mm": shift(0, 0, -1.0),
        "tilt 1 deg about x": tilt("x", 1.0),
        "tilt 1 deg about y": tilt("y", 1.0),
        "stretch 5%": uniform(0.05),
        "stretch 10%": uniform(0.10),
        "neck 10%": neck(0.10, 3.0),
        "neck 10%, z +0.2, tilt 0.5 deg": neck(0.10, 3.0)
        + shift(0, 0, 0.2)
        + tilt("y", 0.5),
    }


def gradients(values: np.ndarray, step: float) -> np.ndarray:
    """d/dx and d/dy, (2, ..., rows, columns), of the plane fitted around each point
    with Gaussian weights, as the Rust code does. NaN marks missing points."""
    reach = np.arange(-int(4 * WIDTH_OF_FIT), int(4 * WIDTH_OF_FIT) + 1)
    weight = np.exp(-0.5 * (reach / WIDTH_OF_FIT) ** 2)
    present = np.isfinite(values)
    filled = np.where(present, values, 0.0)

    def moment(a: np.ndarray, px: int, py: int) -> np.ndarray:
        a = correlate1d(a.astype(float), weight * reach**px, axis=-1, mode="constant")
        return correlate1d(a, weight * reach**py, axis=-2, mode="constant")

    powers = [(0, 0), (1, 0), (0, 1)]
    left = np.stack(
        [
            np.stack([moment(present, a + c, b + d) for c, d in powers], -1)
            for a, b in powers
        ],
        -2,
    )
    right = np.stack([moment(filled, *p) for p in powers], -1)
    left[~present] = np.eye(3)
    slopes = np.linalg.solve(left, right[..., None])[..., 1:, 0] / step
    slopes[~present] = np.nan
    return np.moveaxis(slopes, -1, 0)


def green_strain(displacements: np.ndarray, step: float) -> np.ndarray:
    """E11, E22, E12 on the surface, (steps, 3, rows, columns), from (steps, 2 or 3, ...).
    A rigid motion gives none, if all three displacements are known."""
    dx, dy = gradients(displacements, step)
    e11 = dx[:, 0] + (dx**2).sum(1) / 2
    e22 = dy[:, 1] + (dy**2).sum(1) / 2
    e12 = (dy[:, 0] + dx[:, 1] + (dx * dy).sum(1)) / 2
    return np.stack([e11, e22, e12], 1)


def grid_mesh(size: tuple[float, float], cells: float) -> tuple[np.ndarray, np.ndarray]:
    """Four-node elements of about `cells` pixels, on a rectangle from the origin."""
    nx, ny = (int(np.ceil(s / cells)) for s in size)
    x, y = np.meshgrid(np.linspace(0, size[0], nx + 1), np.linspace(0, size[1], ny + 1))
    first = (np.arange(ny)[:, None] * (nx + 1) + np.arange(nx)).ravel()
    elements = np.stack([first, first + 1, first + nx + 2, first + nx + 1], 1)
    return np.c_[x.ravel(), y.ravel()], elements


class Setup:
    """The sheet, its images and its points. `shape` is that of the images."""

    def __init__(self, shape: tuple[int, int], threads: int, margin: int = 90):
        self.threads = threads
        height, width = shape
        self.centre = np.array([(width - 1) / 2, (height - 1) / 2])  # pixels
        size = width - 1 - 2 * margin, height - 1 - 2 * margin
        # Small elements, because the displacements within them are bilinear: at most
        # e L (0.77 / 8) (h / L)^2 = 1e-4 pixels off in the neck.
        nodes, self.elements = grid_mesh(size, 8.0)
        self.nodes = nodes + margin
        self.rig = Rig(shape, SCALE, tuple(self.centre * SCALE))
        lines = [
            np.arange(margin + STEP // 2, n - 1 - margin, STEP) for n in (width, height)
        ]
        self.points = Points(*lines)
        self.x, self.y = np.meshgrid(*(line * SCALE for line in lines))
        seed = lines[0][len(lines[0]) // 2], lines[1][len(lines[1]) // 2]
        self.marks = Marks.on(
            self.rig,
            np.array([[margin, seed[1]], [width - 1 - margin, seed[1]]]) * SCALE,
        )
        at = self.rig.project(
            np.array([[*np.array(seed) * SCALE, 0.0]]), self.rig.turns[0]
        )[0]
        white = speckle_pattern(self.nodes, levels=(255.0, 255.0), texels=1)
        still = np.zeros((1, len(self.nodes), 3))
        turns = (self.rig.turns[0], 0.0)
        left, front = render(
            self.rig, self.nodes, self.elements, still, white, turns, 1, 0.0
        )
        self.job = Job(SCALE, tuple(np.rint(at).astype(int)), region=left[0] > 127)
        self.flat_job = Job(SCALE, tuple(int(v) for v in seed), region=front[0] > 127)
        self.pattern = speckle_pattern(self.nodes)

    def true(self, names: list[str]) -> np.ndarray:
        """(motions, 3, rows, columns) in mm."""
        at = np.c_[self.x.ravel(), self.y.ravel()] - self.centre * SCALE
        moved = motions(at)
        return np.array([moved[n].T.reshape(3, *self.x.shape) for n in names])

    def images(self, names: list[str]) -> np.ndarray:
        """Of the cameras left, right and front, first undeformed: (3, 1 + motions, ...)."""
        moved = motions((self.nodes - self.centre) * SCALE)
        moved = np.array([np.zeros((len(self.nodes), 3)), *(moved[n] for n in names)])
        turns = (*self.rig.turns, 0.0)
        return render(
            self.rig,
            self.nodes,
            self.elements,
            moved,
            self.pattern,
            turns,
            threads=self.threads,
        )

    def stereo(self, images: np.ndarray, calibration) -> np.ndarray:
        found = correlate(
            self.job,
            calibration,
            images[:2, 0],
            images[:2, 1:],
            self.marks,
            self.threads,
        )
        return on_grid(found, self.x, self.y, STEP * SCALE)

    def plane(self, images: np.ndarray) -> np.ndarray:
        found = dic.correlate(
            self.flat_job, self.points, images[2, 0], list(images[2, 1:]), self.threads
        )
        return np.stack(found, 1) * SCALE


def noisy(images: np.ndarray, noise: bool, seed: int = 1) -> np.ndarray:
    random = np.random.default_rng(seed)
    flat = images.reshape(-1, *images.shape[-2:])
    out = [record(i, TYPICAL_NOISE if noise else None, random) for i in flat]
    return np.array(out).reshape(images.shape)


def calibration_error(found, rig: Rig) -> dict[str, float]:
    true = rig.calibration()
    return {
        "focal length, camera 1, relative": found.cam0.fx / true.cam0.fx - 1,
        "focal length, camera 2, relative": found.cam1.fx / true.cam1.fx - 1,
        "principal point x, camera 1, px": found.cam0.cx - true.cam0.cx,
        "principal point y, camera 1, px": found.cam0.cy - true.cam0.cy,
        "stereo angle, degrees": found.rotation[1] - true.rotation[1],
        "baseline, relative": float(
            np.linalg.norm(found.translation) / np.linalg.norm(true.translation) - 1
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--size", type=int, nargs=2, default=(1265, 1169), help="of the images, pixels"
    )
    parser.add_argument("--poses", type=int, default=24, help="of the target")
    parser.add_argument("--threads", type=int, default=3)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    clock = time.perf_counter
    setup = Setup(tuple(args.size[::-1]), args.threads)
    names = list(motions(np.zeros((1, 2))))
    start = clock()
    drawn = setup.images(names)
    seconds = {"render, per image": (clock() - start) / (3 * drawn.shape[1])}
    true = setup.true(names)
    true_strain = green_strain(true, STEP * SCALE)
    interior = np.s_[..., 2:-2, 2:-2]
    edge = np.ones(setup.x.shape, bool)
    edge[2:-2, 2:-2] = False

    start = clock()
    target = Target()
    plates = noisy(
        target_images(setup.rig, target, args.poses, 1, args.threads), True, 2
    )
    seconds["render the target, all"] = clock() - start
    start = clock()
    estimated, reprojection, used = calibrate(plates, target, args.threads)
    seconds["calibrate"] = clock() - start
    report = {
        "calibration": calibration_error(estimated, setup.rig),
        "reprojection": reprojection,
        "poses": [used, args.poses],
        "motions": names,
        "errors": {},
    }
    print(f"calibration from {used} of {args.poses} poses, {reprojection:.4f} px RMS:")
    for key, value in report["calibration"].items():
        print(f"  {key}: {value:+.2e}")

    runs = {}
    for grey in ("clean", "noise"):
        images = noisy(drawn, grey == "noise")
        start = clock()
        runs["2D", grey] = setup.plane(images)
        seconds[f"2D DIC, {grey}, per step"] = (clock() - start) / len(names)
        for name, calibration in (
            ("exact", setup.rig.calibration()),
            ("estimated", estimated),
        ):
            start = clock()
            runs[name, grey] = setup.stereo(images, calibration)
            seconds[f"stereo DIC, {name}, {grey}, per step"] = (clock() - start) / len(
                names
            )

    for (name, grey), measured in runs.items():
        components = "UVW"[: measured.shape[1]]
        error = (measured - true[:, : len(components)]) / SCALE
        strain = green_strain(measured, STEP * SCALE) - true_strain
        print(f"\n### {name}, {grey}\n")
        heads = [f"{c}, px" for c in components] + ["E11", "E22", "E12, 1e-6"]
        print(
            "| Motion | " + " | ".join(heads) + " |\n" + "|---" * (len(heads) + 1) + "|"
        )
        rows = []
        for t, motion in enumerate(names):
            both = [(e.mean(), e.std()) for e in (c[interior] for c in error[t])]
            strains = [
                (1e6 * e.mean(), 1e6 * e.std())
                for e in (c[interior] for c in strain[t])
            ]
            cells = [f"{b:+.4f} ± {s:.4f}" for b, s in both]
            cells += [f"{b:+.0f} ± {s:.0f}" for b, s in strains]
            print(f"| {motion} | " + " | ".join(cells) + " |")
            rows.append([*both, *strains])
        rms = np.sqrt((error[interior] ** 2).mean((0, 2, 3)))
        strain_rms = np.sqrt((strain[interior] ** 2).mean((0, 2, 3)))
        at_edge = error[..., edge]
        summary = {
            "rms_px": rms.tolist(),
            "strain_rms": strain_rms.tolist(),
            "edge_rms_px": np.sqrt((at_edge**2).mean((0, 2))).tolist(),
            "edge_max_px": np.abs(at_edge).max((0, 2)).tolist(),
        }
        for key, values in summary.items():
            print(f"{key}: " + ", ".join(f"{v:.3g}" for v in values))
        if (name, grey) in EXPECTED:
            limits = EXPECTED[name, grey]
            passed = [*(rms <= limits[:3]), strain_rms.max() <= limits[3]]
            print(f"expected at most {limits}: {['no', 'yes'][all(passed)]} {passed}")
            summary["expected"] = limits
        report["errors"][f"{name}, {grey}"] = {"motions": rows, **summary}
    report["seconds"] = seconds
    print()
    for key, value in seconds.items():
        print(f"{key}: {value:.2f} s")
    (args.output / "errors.json").write_text(
        json.dumps(report, indent=1, default=float) + "\n"
    )


if __name__ == "__main__":
    main()
