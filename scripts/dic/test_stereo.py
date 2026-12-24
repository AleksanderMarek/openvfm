"""uv run --project scripts/dic --with pytest pytest scripts/dic"""

import cv2
import numpy as np
import pytest
from scipy.spatial.transform import Rotation

import known_motions as known
from stereo import (
    Found,
    Marks,
    Rig,
    Target,
    calibrate,
    level,
    on_grid,
    specimen_axes,
    target_images,
)
from stereo_images import Mesh, surface

RIG = Rig((480, 640), 0.02, (6.39, 4.79))


def test_exact_calibration_projects_like_the_rig():
    """Through pyvale's parameters, by OpenCV, into both cameras."""
    points = np.random.default_rng(1).uniform([0, 0, -1], [12, 9, 1], (20, 3))
    c = RIG.calibration()
    rotation, shift = RIG.pose(RIG.turns[0])
    seen = points * [1, 1, -1] @ rotation.T + shift
    second = Rotation.from_euler("xyz", c.rotation, degrees=True).as_matrix()
    for camera, turn, r, t in (
        (c.cam0, RIG.turns[0], np.eye(3), np.zeros(3)),
        (c.cam1, RIG.turns[1], second, c.translation),
    ):
        pixels, _ = cv2.projectPoints(
            seen, cv2.Rodrigues(r)[0], t, camera.camera_matrix, camera.distortion
        )
        assert pixels[:, 0] == pytest.approx(RIG.project(points, turn), abs=1e-7)


def test_axes_of_the_specimen():
    """Marks on a slope, not along x."""
    marks = Marks.on(RIG, np.array([[1.0, 2.0], [9.0, 5.0]]))
    x, y = np.meshgrid(np.linspace(0, 12, 5), np.linspace(0, 9, 4))
    points = np.c_[x.ravel(), y.ravel(), np.zeros(x.size)]
    rotation, shift = RIG.pose(RIG.turns[0])
    seen = points @ rotation.T + shift
    origin, axes, apart = specimen_axes(seen, RIG.calibration().cam0, marks)
    assert apart == pytest.approx(1)
    assert (seen - origin) @ axes.T == pytest.approx(points - [1, 2, 0], abs=1e-9)
    # Towards the cameras is positive.
    nearer = (points + [0, 0, -0.1]) @ rotation.T + shift
    assert ((nearer - origin) @ axes.T)[:, 2] == pytest.approx(0.1)


def test_known_motions():
    """Images, correlation, axes and grid, against true displacements."""
    setup = known.Setup((480, 640), threads=2, margin=70)
    names = ["z +0.5 mm", "tilt 1 deg about x", "neck 10%"]
    images = known.noisy(setup.images(names), False)
    found = setup.stereo(images, setup.rig.calibration())
    error = (found - setup.true(names)) / known.SCALE
    assert np.isfinite(error).all()
    interior = error[..., 2:-2, 2:-2]
    assert np.abs(interior.mean((2, 3))).max() < 0.004
    assert interior[:, :2].std((2, 3)).max() < 0.012
    assert interior[:, 2].std((1, 2)).max() < 0.012


def test_calibration_from_images():
    target = Target(7, 5, hollow=((1, 1), (1, 3), (5, 3)))
    images = known.noisy(target_images(RIG, target, 8, threads=2), True)
    found, error, used = calibrate(images, target, threads=2)
    assert used >= 6
    assert error < 0.02
    off = known.calibration_error(found, RIG)
    assert abs(off["focal length, camera 1, relative"]) < 2e-3
    assert abs(off["stereo angle, degrees"]) < 0.01


def test_strain_ignores_a_rigid_motion():
    x, y = np.meshgrid(np.arange(20) * 0.16, np.arange(15) * 0.16)
    flat = np.stack([x, y, 0 * x])
    turned = Rotation.from_euler("xy", [2, -1], degrees=True).as_matrix()
    moved = np.einsum("ij,jrc->irc", 1.05 * turned - np.eye(3), flat)[None]
    strain = known.green_strain(moved, 0.16)
    expected = (1.05**2 - 1) / 2
    assert strain[0, :2] == pytest.approx(expected, abs=1e-12)
    assert strain[0, 2] == pytest.approx(0, abs=1e-12)


def test_surface_of_a_stretched_sheet():
    nodes = np.array([[0, 0], [10, 0], [10, 10], [0, 10]], float)
    mesh = Mesh(nodes, np.array([[0, 1, 2, 3]]), None, None, 0).quadratic()
    u = np.stack([mesh.nodes * [-0.05, 0.1]] * 2)
    moved = surface(mesh, u, 2.0, np.array([5.0, 5.0]), 0.4, np.zeros(2))
    thinner = 1 - 1 / (0.95 * 1.1)
    assert moved[..., :2] == pytest.approx(u)
    assert moved[0, :, 2] == pytest.approx(0.2 - thinner)
    assert moved[1, :, 2] == pytest.approx(0.4 - thinner)


def test_interpolation_to_the_grid():
    """Planes exactly, smooth fields closely, and no values far from any point."""
    a, b = np.meshgrid(np.arange(20.0), np.arange(20.0))
    points = np.c_[a.ravel() + 0.02 * b.ravel(), b.ravel(), np.zeros(a.size)]

    def field(x, y):
        return np.stack([1 + 0.2 * x - 0.1 * y, np.sin(x / 4), np.cos(y / 5)])

    moved = field(*points.T[:2]).T[None]
    moved = np.concatenate([moved, moved])
    moved[1, 37] = np.nan  # not found in one step
    x, y = np.meshgrid(np.arange(3.3, 15), np.arange(3.7, 15))
    x[0, 0] = np.nan
    values = on_grid(Found(points, moved, 1.0), x, y, 1.0)
    error = values - field(x, y)
    assert np.isnan(error[:, :, 0, 0]).all()
    assert np.nanmax(np.abs(error[:, 0])) < 1e-10
    assert np.nanmax(np.abs(error)) < 2e-3
    with pytest.raises(ValueError, match="not found"):
        on_grid(Found(points, moved, 1.0), x + 10, y, 1.0)
    # Or no value for those alone, here right of the last column of points.
    kept = on_grid(Found(points, moved, 1.0), x + 6.6, y, 1.0, leave_out=1.25)
    assert np.isfinite(kept[0, 0, 1]).tolist() == (x[1] + 6.6 < 20).tolist()


def test_level_removes_only_the_tilt():
    x, y = np.meshgrid(np.linspace(0, 9, 10), np.linspace(0, 6, 7))
    flat = np.stack([x, y, 0 * x])
    stretch = np.stack([0.02 * x, -0.01 * y, 0 * x + 0.3])
    turn = Rotation.from_rotvec([1, -2, 0], degrees=True)  # no turn in the plane
    centre = (flat + stretch).mean((1, 2))
    moved = turn.apply((flat + stretch).reshape(3, -1).T - centre) + centre
    moved = moved.T.reshape(flat.shape) - flat
    assert level(x, y, moved[None])[0] == pytest.approx(stretch, abs=1e-12)
