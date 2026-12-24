"""Stereo DIC with pyvale: images by two cameras, calibration, and displacements on the
grid of the specimen.

Axes of the specimen: x to the right and y down, as in the 2D images, with the sheet in
the plane z = 0. Out-of-plane positions and displacements are positive towards the
cameras. Lengths are in mm.
"""

import contextlib
import json
import tempfile
from dataclasses import dataclass, replace
from pathlib import Path

import cv2
import numpy as np
import riley
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from dic import Job, dic
from render import Pattern, textured_mesh

with tempfile.TemporaryDirectory() as folder, contextlib.chdir(folder):
    from pyvale import calib

# OpenCV and pyvale have y down and z away from the camera, Riley has y up and z towards it.
FLIP = np.diag([1.0, -1.0, -1.0])


@dataclass(frozen=True)
class Rig:
    """Two equal cameras without distortion, turned by plus and minus half of `angle`
    about the vertical axis. Both look at `centre`, from a distance which gives
    `mm_per_pixel` there. The defaults are a 50 mm lens and pixels of 3.45 micrometres,
    which gives a distance of 293 mm for 0.0202 mm per pixel."""

    shape: tuple[int, int]
    mm_per_pixel: float
    centre: tuple[float, float]  # on the specimen, mm
    angle: float = 20.0  # degrees
    focal: float = 50.0 / 0.00345  # pixels

    @property
    def distance(self) -> float:
        return self.focal * self.mm_per_pixel

    @property
    def turns(self) -> tuple[float, float]:
        return -self.angle / 2, self.angle / 2

    def pose(self, turn: float) -> tuple[np.ndarray, np.ndarray]:
        """R and t of a camera: R (x, y, z) + t is a point of the specimen, with z
        away from the cameras, in the frame of the camera."""
        turned = Rotation.from_euler("y", turn, degrees=True).as_matrix()
        rotation = FLIP @ turned.T @ FLIP
        towards = np.array([0, 0, self.distance])
        return rotation, towards - rotation @ np.array([*self.centre, 0.0])

    def project(self, points: np.ndarray, turn: float) -> np.ndarray:
        """Pixels of points (n, 3) of the specimen."""
        rotation, shift = self.pose(turn)
        seen = points * [1, 1, -1] @ rotation.T + shift
        middle = (np.array(self.shape[::-1]) - 1) / 2
        return self.focal * seen[:, :2] / seen[:, 2:] + middle

    def camera(
        self, turn: float, samples: int, blur: float, background: float
    ) -> riley.Camera:
        a = np.radians(turn)
        aim = np.array([self.centre[0], -self.centre[1], 0.0])
        height, width = self.shape
        return riley.Camera(
            pixels_num=(width, height),
            pixels_size=(1.0, 1.0),
            pos_world=tuple(aim + self.distance * np.array([np.sin(a), 0, np.cos(a)])),
            rot_world=(0.0, float(a), 0.0),
            roi_cent_world=tuple(aim),
            focal_length=self.focal,
            sub_sample=samples,
            background_value=background,
            psf_type=riley.PsfType.gaussian if blur else riley.PsfType.pixel_box,
            psf_sigma_x=blur,
            psf_sigma_y=blur,
            psf_support_rad=4 * blur,
        )

    def calibration(self) -> calib.Calib:
        """The exact one, as pyvale wants it."""
        (r0, t0), (r1, t1) = (self.pose(turn) for turn in self.turns)
        rotation = r1 @ r0.T
        x, y = (np.array(self.shape[::-1]) - 1) / 2
        one, two = (
            calib.CamIntrinsics(self.focal, self.focal, 0.0, x, y, np.zeros(5))
            for _ in range(2)
        )
        return calib.Calib(
            one,
            two,
            t1 - rotation @ t0,
            Rotation.from_matrix(rotation).as_euler("xyz", degrees=True),
        )


def render(
    rig: Rig,
    nodes: np.ndarray,
    elements: np.ndarray,
    displacements: np.ndarray,
    pattern: Pattern,
    turns: tuple[float, ...] | None = None,
    samples: int = 4,
    blur: float = 0.5,
    background: float = 0.0,
    threads: int = 3,
) -> np.ndarray:
    """Grey levels, not rounded, of shape (cameras, steps, *shape), of a flat sheet.
    `nodes` (x, y) in mm / `rig.mm_per_pixel`, the unit of the pattern, and
    `displacements` (steps, nodes, 3) in mm. By default the cameras are those of the
    rig; `turns` gives others at the same distance, such as (0,) for the one of 2D DIC."""
    size = rig.mm_per_pixel
    mesh = textured_mesh(nodes, elements, displacements / size, pattern, size=size)
    cameras = [
        rig.camera(turn, samples, blur, background) for turn in turns or rig.turns
    ]
    config = riley.RasterConfig(
        parallel=threads, save_strategy=riley.SaveStrategy.memory
    )
    return riley.raster([mesh], cameras, config)[:, :, 0]


NEIGHBOURS = 16  # of a grid point, for interpolation
REACH = 1.5  # steps from a grid point to the nearest point found, at most
# A point needs this fraction of its subset on the specimen. pyvale correlates the whole
# subset, with the background in it, so points on the edge are off by up to 0.07 pixels.
# In 2D the grid stays 4 pixels from straight edges. Here pyvale's points may lie
# anywhere, so leave out those nearest to the edge. A larger fraction loses more at
# notches, where displacements must then be extrapolated, than it gains.
PARTIAL_SUBSET = 0.6


# --- Calibration -------------------------------------------------------------------------


@dataclass(frozen=True)
class Target:
    """A plate of dots on a square grid. The three `hollow` ones, (column, row) from the
    top left, are rings and give the orientation. The sizes keep both kinds within the
    500 to 10000 pixels of area which pyvale looks for, at 0.02 mm per pixel."""

    columns: int = 12
    rows: int = 9
    spacing: float = 1.6
    dot: float = 1.1  # diameters
    hole: float = 0.7
    hollow: tuple[tuple[int, int], ...] = ((2, 2), (2, 6), (9, 6))

    @classmethod
    def sized(cls, factor: float) -> "Target":
        """The default plate, larger or smaller. At another scale the dots need it."""
        plate = cls()
        lengths = {n: factor * getattr(plate, n) for n in ("spacing", "dot", "hole")}
        return replace(plate, **lengths)

    def pattern(
        self, mm_per_pixel: float, texels: int = 2
    ) -> tuple[Pattern, np.ndarray]:
        """Also the corners of the plate, about its centre, in pixels."""
        size = np.array([self.columns, self.rows]) * self.spacing / mm_per_pixel
        count = np.ceil(size * texels).astype(int) + 1
        x, y = ((np.arange(n) - (n - 1) / 2) / texels * mm_per_pixel for n in count)
        cell = [
            np.clip(np.rint(v / self.spacing + (n - 1) / 2), 0, n - 1)
            for v, n in ((x, self.columns), (y, self.rows))
        ]
        away = [
            v - (c - (n - 1) / 2) * self.spacing
            for v, c, n in ((x, cell[0], self.columns), (y, cell[1], self.rows))
        ]
        radius = np.hypot(away[0], away[1][:, None]) / mm_per_pixel * texels

        def inside(diameter: float) -> np.ndarray:
            edge = diameter / 2 / mm_per_pixel * texels
            return np.clip(edge - radius + 0.5, 0, 1)

        ring = np.zeros(radius.shape, bool)
        for column, row in self.hollow:
            ring |= (cell[0] == column) & (cell[1][:, None] == row)
        black = inside(self.dot) - ring * inside(self.hole)
        half = (count - 1) / 2 / texels
        corners = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) * (half - 1)
        return Pattern(
            np.rint(200 - 160 * black).astype(np.uint8), *-half, texels
        ), corners


def target_images(
    rig: Rig,
    target: Target,
    poses: int = 24,
    seed: int = 1,
    threads: int = 3,
    blur: float = 0.5,
) -> np.ndarray:
    """Images (cameras, poses, *shape) of the target, held by hand: turned by up to 25
    degrees out of plane and 10 in it, and moved within the view and by up to 2.5 times
    the spacing of the dots in depth."""
    pattern, corners = target.pattern(rig.mm_per_pixel)
    random = np.random.default_rng(seed)
    angles = random.uniform([-25, -25, -10], [25, 25, 10], (poses, 3))
    room = np.array(rig.shape[::-1]) * rig.mm_per_pixel / 2 - np.ptp(corners, 0) * (
        rig.mm_per_pixel / 2
    )
    room = np.maximum(room, 0) + 0.5 * target.spacing
    moves = random.uniform(-1, 1, (poses, 3)) * [*room, 2.5 * target.spacing]
    flat = np.c_[corners * rig.mm_per_pixel, np.zeros(4)]
    placed = Rotation.from_euler("xyz", angles, degrees=True).as_matrix()
    placed = np.einsum("pij,nj->pni", placed, flat) + moves[:, None]
    placed += [*rig.centre, 0]
    return render(
        rig,
        corners,
        np.array([[0, 1, 2, 3]]),
        placed - flat,
        pattern,
        blur=blur,
        background=120.0,
        threads=threads,
    )


def calibrate(
    images: np.ndarray, target: Target, threads: int = 3
) -> tuple[calib.Calib, float, int]:
    """From 8-bit images (2, poses, *shape) of the target, by pyvale. Also the RMS
    error of reprojection in pixels, and the number of poses it could use."""
    with tempfile.TemporaryDirectory() as folder:
        # pyvale reads the images from files only.
        names = [
            [Path(folder) / f"cam{c}_{n:02d}.png" for n in range(images.shape[1])]
            for c in (0, 1)
        ]
        for c in (0, 1):
            for name, image in zip(names[c], images[c]):
                cv2.imwrite(str(name), image)
        dots0, dots1, grid, *_ = calib.detect_dots(
            *names,
            grid_height=target.rows,
            grid_width=target.columns,
            grid_spacing=target.spacing,
            hollow_dots=list(target.hollow),
        )
    found, *errors = calib.calibrate_stereo(
        dots0,
        dots1,
        grid,
        img_dims=images.shape[:1:-1],
        optimize_distortion=False,
        precision=1e-9,
        max_iter=200,
        num_threads=threads,
    )
    return found, float(np.sqrt(np.mean(np.square(errors)))), len(grid)


# --- Correlation and axes of the specimen --------------------------------------------------


@dataclass(frozen=True)
class Marks:
    """Two points of the undeformed specimen which can be recognised in the image of the
    first camera. They give the origin and the direction of the axes in the plane."""

    pixels: np.ndarray  # (2, 2)
    mm: np.ndarray  # (2, 2)

    @classmethod
    def on(cls, rig: Rig, mm: np.ndarray) -> "Marks":
        flat = np.c_[mm, np.zeros(2)]
        return cls(rig.project(flat, rig.turns[0]), np.asarray(mm, float))


@dataclass
class Found:
    """In the axes of the specimen, at the points of pyvale's grid that were found."""

    points: np.ndarray  # (points, 3), before loading
    displacements: np.ndarray  # (steps, points, 3), NaN where the match failed
    marks_apart: float  # distance of the marks, measured / true


def correlate(
    job: Job,
    calibration: calib.Calib,
    references: np.ndarray,
    deformed: np.ndarray,
    marks: Marks,
    threads: int,
    **options,
) -> Found:
    """`references` (2, *shape) and `deformed` (2, steps, *shape), 8-bit. The seed and
    the mask of `job` are those of the first camera."""
    references = [np.ascontiguousarray(image) for image in references]
    result = dic.calculate_3d(
        reference=references,
        deformed=[np.ascontiguousarray(images) for images in deformed],
        calibration=calibration,
        roi_mask=np.ascontiguousarray(job.mask(references[0].shape)),
        seed=[job.seed],
        num_threads=threads,
        output_results=False,
        print_level=0,
        **job.settings() | {"partial_subset": PARTIAL_SUBSET} | options,
    ).stereo
    positions = np.stack([result.x_mm, result.y_mm, result.z_mm], -1)
    # The first frame is the reference pair. pyvale drops a later pair which equals it.
    if len(positions) != deformed.shape[1] + 1:
        raise ValueError("a pair of images is the same as the reference pair")
    found = result.converged & np.isfinite(positions).all(-1)
    positions[~found] = np.nan
    positions = positions[:, found[0]]
    origin, axes, apart = specimen_axes(positions[0], calibration.cam0, marks)
    positions = (positions - origin) @ axes.T
    positions[..., :2] += marks.mm[0]
    return Found(positions[0], positions[1:] - positions[0], apart)


def specimen_axes(
    points: np.ndarray, camera: calib.CamIntrinsics, marks: Marks
) -> tuple[np.ndarray, np.ndarray, float]:
    """Origin (the first mark) and rows x, y, z in the frame of the first camera, from
    the plane through the points of the undeformed specimen, which must be flat."""
    centre = points.mean(0)
    normal = np.linalg.svd(points - centre, full_matrices=False)[2][2]
    normal *= -np.sign(normal[2])  # towards the camera
    rays = cv2.undistortPoints(
        marks.pixels[:, None], camera.camera_matrix, camera.distortion
    )
    rays = np.c_[rays[:, 0], np.ones(2)]
    first, second = rays * (centre @ normal / (rays @ normal))[:, None]
    along = (second - first) / np.linalg.norm(second - first)
    across = np.cross(-normal, along)  # from x to y, seen from the cameras
    true = marks.mm[1] - marks.mm[0]
    length = np.linalg.norm(true)
    c, s = true / length
    axes = np.array([c * along - s * across, s * along + c * across, normal])
    return first, axes, np.linalg.norm(second - first) / length


def on_grid(
    found: Found,
    x: np.ndarray,
    y: np.ndarray,
    step: float,
    leave_out: float | None = None,
) -> np.ndarray:
    """Displacements (steps, 3, *x.shape) at the points of a grid, NaN where `x` is.
    pyvale's points are regular in the image and not on the specimen, so interpolate
    between the nearest 16 by cubic radial functions, which are exact for planes. `step`
    is the pitch in mm. Points at edges are extrapolated, by at most `REACH` steps, and
    farther ones are an error. With `leave_out`, those farther than so many steps have no
    value instead: at the ends of narrow slots extrapolation can be wrong by pixels."""
    kept = np.isfinite(found.displacements).all((0, 2))
    points = found.points[kept, :2] / step
    wanted = np.isfinite(x)
    targets = np.c_[x[wanted], y[wanted]] / step
    distance, near = cKDTree(points).query(targets, k=NEIGHBOURS)
    far = distance[:, 0] > (leave_out or REACH)
    if far.any() and leave_out:
        wanted[wanted] = ~far
        targets, distance, near = targets[~far], distance[~far], near[~far]
    elif far.any():
        raise ValueError(f"{far.sum()} of {len(far)} grid points were not found")
    # One small system for each target gives the weights of its neighbours.
    away = points[near] - targets[:, None]
    plane = np.concatenate([np.ones((*near.shape, 1)), away], 2)
    left = np.zeros((len(targets), NEIGHBOURS + 3, NEIGHBOURS + 3))
    left[:, :-3, :-3] = np.linalg.norm(away[:, :, None] - away[:, None], axis=3) ** 3
    left[:, :-3, -3:] = plane
    left[:, -3:, :-3] = plane.transpose(0, 2, 1)
    right = np.zeros((len(targets), NEIGHBOURS + 3, 1))
    right[:, :-3, 0] = distance**3
    right[:, -3] = 1
    weights = np.linalg.solve(left, right)[:, :-3, 0]
    values = found.displacements[:, kept]
    out = np.full((len(values), 3, *x.shape), np.nan)
    for t, value in enumerate(values):
        out[t][:, wanted] = np.einsum("pn,pni->ip", weights, value[near])
    return out


def level(x: np.ndarray, y: np.ndarray, displacements: np.ndarray) -> np.ndarray:
    """Displacements (steps, 3, *x.shape) in axes which tilt with the sheet: every step
    is turned about its centre until the plane through the sheet is parallel to that
    before loading. A two-dimensional F from Ux and Uy needs this: on a tilted sheet the
    slope of the thinning surface looks like strain, of 1e-4 for a tilt of 0.3 degrees."""
    wanted = np.isfinite(x)
    flat = np.c_[x[wanted], y[wanted], np.zeros(wanted.sum())]
    out = np.full_like(displacements, np.nan)
    for t, grids in enumerate(displacements):
        moved = flat + grids[:, wanted].T
        centre = moved.mean(0)
        normal = np.linalg.svd(moved - centre, full_matrices=False)[2][2]
        normal *= np.sign(normal[2])
        turn = Rotation.align_vectors([[0, 0, 1]], [normal])[0]
        out[t][:, wanted] = (turn.apply(moved - centre) + centre - flat).T
    return out


def write_setup(
    path: Path, rig: Rig, seed: tuple[int, int], marks: Marks, **more: float
) -> None:
    setup = {
        "mm_per_pixel": rig.mm_per_pixel,
        "seed": [int(v) for v in seed],
        "marks_pixels": marks.pixels.tolist(),
        "marks_mm": marks.mm.tolist(),
        "angle_degrees": rig.angle,
        "distance_mm": rig.distance,
        "focal_pixels": rig.focal,
        **more,
    }
    path.write_text(json.dumps(setup, indent=1) + "\n")
