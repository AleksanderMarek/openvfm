"""Images of a real specimen as they would look if it had moved in a given way, for example
as in an FE model: the photographs before loading, deformed. To use from Python.

The surface is given in axes of the specimen, mm, and seen through the calibration of the
two cameras, with the distortion of the lenses. So the speckles, the light, the edges and the
errors of DIC are those of the test. Take other photographs than the reference of the DIC,
so that the noise of the camera is new. The interpolation lowers this noise a little.
"""

from dataclasses import dataclass

import cv2
import numpy as np
from scipy.ndimage import map_coordinates, spline_filter
from scipy.spatial.transform import Rotation

from stereo import calib


@dataclass(frozen=True)
class View:
    """Of two cameras on a specimen, whose `origin` and axes (rows) are given in the frame
    of the first camera, as by `stereo.specimen_axes`."""

    calibration: calib.Calib
    origin: np.ndarray
    axes: np.ndarray

    def project(self, points: np.ndarray, camera: int) -> np.ndarray:
        """Pixels (..., 2), x and y, of points (..., 3) of the specimen."""
        seen = points.reshape(-1, 3) @ self.axes + self.origin
        lens = (self.calibration.cam0, self.calibration.cam1)[camera]
        turn, shift = np.zeros(3), np.zeros(3)
        if camera == 1:
            angles = self.calibration.rotation
            turn = Rotation.from_euler("xyz", angles, degrees=True).as_rotvec()
            shift = np.asarray(self.calibration.translation, float)
        pixels, _ = cv2.projectPoints(
            seen, turn, shift, lens.camera_matrix, np.asarray(lens.distortion, float)
        )
        return pixels.reshape(*points.shape[:-1], 2)


def deform(
    image: np.ndarray,
    view: View,
    camera: int,
    x: np.ndarray,
    y: np.ndarray,
    height: np.ndarray,
    motion: np.ndarray,
    rounds: int = 25,
) -> np.ndarray:
    """`image` (8-bit) after the surface has moved by `motion` (rows, columns, 3). `x`, `y`
    are the lines of a regular grid in mm which covers the specimen and a margin, and
    `height` its z before loading, (rows, columns). Pixels which the grid does not reach
    keep their value."""
    flat = np.stack([*np.meshgrid(x, y), height], -1)
    before, after = view.project(flat, camera), view.project(flat + motion, camera)
    before, after = (
        [spline_filter(p[..., i], 3) for i in (0, 1)] for p in (before, after)
    )

    def at(field: list[np.ndarray], place: np.ndarray) -> np.ndarray:
        return np.array(
            [map_coordinates(f, place, order=3, mode="nearest", prefilter=False) for f in field]
        )

    # Where in the grid (row, column) is the point seen at each pixel now? `after` is close
    # to an affine map, whose inverse gives the first guess and the steps.
    rows, cols = np.mgrid[: len(y), : len(x)]
    known = np.stack([a.ravel()[::7] for a in (rows, cols, np.ones(rows.shape))])
    seen = at(after, known[:2])
    affine = np.linalg.lstsq(known.T, seen.T, rcond=None)[0].T
    inverse = np.linalg.inv(affine[:, :2])
    pixel = np.array(np.meshgrid(*(np.arange(n) for n in image.shape[::-1])), float)
    first = inverse @ (pixel.reshape(2, -1) - affine[:, 2:])
    size = np.array(rows.shape)[:, None]
    reached = ((first > -5) & (first < size + 4)).all(0)
    pixel, place = pixel.reshape(2, -1)[:, reached], first[:, reached]
    for _ in range(rounds):
        step = inverse @ (pixel - at(after, place))
        place += step
        if np.abs(step).max() < 1e-4:
            break
    inside = ((place >= 0) & (place <= size - 1)).all(0)
    source = at(before, place[:, inside])[::-1]
    grey = map_coordinates(image.astype(float), source, order=5, mode="nearest")
    out = image.copy().ravel()
    out[np.flatnonzero(reached)[inside]] = np.clip(np.rint(grey), 0, 255).astype(np.uint8)
    return out.reshape(image.shape)
