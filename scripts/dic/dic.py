"""Subset-based 2D DIC with pyvale, using the settings of a MatchID job file."""

import contextlib
import json
import tempfile
from dataclasses import dataclass
from pathlib import Path

import cv2
import numpy as np

# pyvale opens an empty log file in the working directory when it is imported.
with tempfile.TemporaryDirectory() as folder, contextlib.chdir(folder):
    from pyvale import dic

# pyvale correlates a point if this fraction of its subset lies on the specimen;
# every point of the MatchID grid has more.
PARTIAL_SUBSET = 0.4


@dataclass(frozen=True)
class Job:
    """What is used of a MatchID job file. Lengths and positions in pixels. The defaults
    are the settings of the job behind `data/full_data_displacement`."""

    mm_per_pixel: float
    seed: tuple[int, int]
    polygon: np.ndarray | None = None
    cut_circles: tuple[tuple[int, int, int], ...] = ()
    region: np.ndarray | None = None  # mask of the specimen, instead of the polygon
    subset: int = 21
    step: int = 8
    precision: float = 0.001
    iterations: int = 20
    threshold: float = 0.9
    smoothing_kernel: int = 5
    max_displacement: int = 100

    @classmethod
    def rendered(cls, folder: Path) -> "Job":
        """For images made by `images.py` from a CalculiX model."""
        setup = json.loads((folder / "setup.json").read_text())
        region = read_image(folder / "mask.png") > 0
        step = setup.get("step", cls.step)
        return cls(
            setup["mm_per_pixel"], tuple(setup["seed"]), region=region, step=step
        )

    @classmethod
    def read(cls, path: Path) -> "Job":
        single: dict[str, str] = {}
        shapes: list[list[str]] = []
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            line = line.strip()
            if not line.startswith("<") or ">=<" not in line:
                continue
            key, value = line[1:-1].split(">=<", 1)
            if key == "Shape":
                shapes.append(value.split(";"))
            else:
                single[key] = value
        # The settings which pyvale is given below, by name.
        expected = {
            "Methodology": "0",  # subsets
            "Correlation": "1",  # affine NSSD, equivalent to ZNSSD
            "Interpolation": "5",  # bicubic spline
            "Transformation": "3",  # quadratic
            "Noise": "2",  # Gaussian prefilter
        }
        for key, value in expected.items():
            if single[key] != value:
                raise SystemExit(f"{path}: {key} = {single[key]} is not supported")
        polygons = [s for s in shapes if s[0] == "2" and s[2] == "False"]
        circles = [s for s in shapes if s[0] == "1" and s[2] == "True"]
        if len(polygons) != 1 or len(polygons) + len(circles) != len(shapes):
            raise SystemExit(f"{path}: expected one polygon with circles cut out")
        numbers = [int(v) for v in polygons[0][3:]]
        count = numbers[0]
        return cls(
            subset=int(single["Subset$size"]),
            step=int(single["Step$size"]),
            mm_per_pixel=float(single["Conversion"]),
            precision=float(single["Precision"]),
            iterations=int(single["Iterations"]),
            threshold=float(single["Correlation$treshold"]),
            smoothing_kernel=int(single["Kernel$size"]),
            max_displacement=int(single["Maximal$rigid"]),
            polygon=np.array(numbers[1 : 1 + 2 * count]).reshape(-1, 2),
            cut_circles=tuple(tuple(int(v) for v in s[3:6]) for s in circles),
            seed=tuple(numbers[1 + 2 * count : 3 + 2 * count]),
        )

    def settings(self) -> dict:
        """For pyvale, in two and three dimensions."""
        return {
            "subset_size": self.subset,
            "subset_step": self.step,
            "correlation_criteria": "ZNSSD",
            "shape_function": "QUAD",
            "optimizer": "ICGN",
            "interpolation_routine": "BSPLINE",
            "max_iterations": self.iterations,
            "precision": self.precision,
            "threshold": self.threshold,
            "max_displacement": self.max_displacement,
            "image_filter_kernel": self.smoothing_kernel,
            "image_filter_sigma": 1.0,
            "partial_subset": PARTIAL_SUBSET,
        }

    def mask(self, shape: tuple[int, int]) -> np.ndarray:
        if self.region is not None:
            return self.region
        mask = np.zeros(shape, np.uint8)
        cv2.fillPoly(mask, [self.polygon], 1)
        rows, cols = np.mgrid[: shape[0], : shape[1]]
        for x, y, radius in self.cut_circles:
            mask[(cols - x) ** 2 + (rows - y) ** 2 < radius**2] = 0
        return mask.astype(bool)


def read_image(path: Path) -> np.ndarray:
    image = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    if image is None:
        raise SystemExit(f"cannot read {path}")
    # A grey palette is read as three equal channels.
    return image if image.ndim == 2 else image[..., 0]


@dataclass
class Points:
    """Columns `x` and rows `y` of the subset centres, in pixels."""

    x: np.ndarray
    y: np.ndarray


def correlate(
    job: Job,
    points: Points,
    reference: np.ndarray,
    deformed: list[np.ndarray],
    threads: int,
    **options,
) -> tuple[np.ndarray, np.ndarray]:
    """`u`, `v` in pixels, of shape (images, rows, columns). NaN where pyvale
    found no match. `options` go to pyvale and override the job."""
    # pyvale places the corners of its subsets at multiples of the step, so the
    # images are cropped to put the centres on the wanted points.
    half = job.subset // 2
    x0, y0 = (int((c.min() - half) % job.step) for c in (points.x, points.y))
    crop = np.s_[y0:, x0:]
    settings = job.settings() | options
    result = dic.calculate_2d(
        np.ascontiguousarray(reference[crop]),
        np.stack([image[crop] for image in deformed]),
        np.ascontiguousarray(job.mask(reference.shape)[crop]),
        [(job.seed[0] - x0, job.seed[1] - y0)],
        num_threads=threads,
        output_results=False,
        layout="MATRIX",
        print_level=0,
        **settings,
    )
    centres_x = np.fmax.reduce(np.asarray(result.ss_x, float), axis=0) + x0
    centres_y = np.fmax.reduce(np.asarray(result.ss_y, float), axis=1) + y0

    def places(found: np.ndarray, wanted: np.ndarray) -> list[int]:
        where = {round(float(v)): i for i, v in enumerate(found) if np.isfinite(v)}
        return [where[int(v)] for v in wanted]

    grid = np.ix_(places(centres_y, points.y), places(centres_x, points.x))
    return tuple(
        np.asarray(a)[(slice(None), *grid)] for a in (result.u_px, result.v_px)
    )
