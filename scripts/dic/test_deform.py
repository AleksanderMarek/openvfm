"""uv run --project scripts/dic --with pytest pytest scripts/dic"""

import numpy as np

from deform import View, deform
from stereo import FLIP, Rig


def test_photographs_follow_a_known_motion():
    """A smooth pattern on a stretched, shifted and lifted sheet, seen by two cameras: the
    pattern is a function of the place on the undeformed sheet, which is known at each pixel."""
    rig = Rig((160, 200), 0.02, (2.0, 1.6))
    rotation, shift = rig.pose(rig.turns[0])
    view = View(rig.calibration(), shift, FLIP @ np.diag([1, -1, 1]) @ rotation.T)
    stretch, moved, lift = np.array([0.97, 1.08]), np.array([0.03, -0.05]), 0.04
    pattern = lambda x, y: 120 + 60 * np.sin(9 * x) * np.cos(7 * y + 1)
    x, y = np.arange(-1, 5.01, 0.1), np.arange(-1, 4.21, 0.1)
    flat = np.stack(np.meshgrid(x, y), -1)
    motion = np.concatenate(
        [flat * (stretch - 1) + moved, np.full((*flat.shape[:2], 1), lift)], -1
    )
    pixels = np.stack(np.meshgrid(np.arange(200), np.arange(160)), -1).reshape(-1, 2)
    for camera in (0, 1):

        def place(height: float, camera: int = camera) -> np.ndarray:
            """Points of the plane z = height which the camera sees at the pixels."""
            corners = np.array([[0, 0], [4, 0], [4, 3], [0, 3.0]])
            seen = view.project(np.c_[corners, np.full(4, height)], camera)
            rows = []
            for (a, b), (u, v) in zip(seen, corners):
                rows += [[a, b, 1, 0, 0, 0, -u * a, -u * b], [0, 0, 0, a, b, 1, -v * a, -v * b]]
            h = np.append(np.linalg.solve(rows, corners.ravel()), 1).reshape(3, 3)
            at = np.c_[pixels, np.ones(len(pixels))] @ h.T
            return at[:, :2] / at[:, 2:]

        def image(at: np.ndarray) -> np.ndarray:
            return np.rint(pattern(*at.T)).reshape(160, 200).astype(np.uint8)

        before = image(place(0.0))
        after = image((place(lift) - moved) / stretch)
        made = deform(before, view, camera, x, y, np.zeros(motion.shape[:2]), motion)
        inside = np.s_[15:-15, 15:-15]  # what comes from outside the photograph is not known
        assert np.abs(made[inside].astype(int) - after[inside]).max() <= 1
        assert np.abs(made[inside].astype(int) - before[inside]).max() > 20
