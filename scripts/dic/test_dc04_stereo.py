"""uv run --project scripts/dic --with pytest pytest scripts/dic"""

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from dc04_stereo import (
    images_for,
    mask,
    read_job,
    register,
    row_angle,
    specimen_axes,
    turn,
)


@pytest.mark.parametrize("tilt", ([8, 0, 0], [0, -5, 0]))
def test_axes_are_right_down_and_towards_the_cameras(tilt):
    """In the frame of the camera y runs down and z away."""
    x, y = (v.ravel() for v in np.meshgrid(np.linspace(-9, 9, 7), np.linspace(-6, 6, 5)))
    turn = Rotation.from_euler("xyz", tilt, degrees=True).as_matrix()
    points = np.c_[x, y, np.zeros(x.size)] @ turn.T + [3, 2, 700]
    centre, axes = specimen_axes(points)
    assert np.linalg.det(axes) == pytest.approx(-1)
    assert (points - centre) @ axes.T == pytest.approx(np.c_[x, y, 0 * x], abs=1e-9)
    nearer = points - 0.2 * turn[:, 2]
    assert ((nearer - centre) @ axes.T)[:, 2] == pytest.approx(0.2)


def test_steps_without_an_image_take_both_neighbours():
    steps = np.array([10, 20, 23])
    assert images_for(steps, 7, [0, 15, 20, 25, 30]) == [15, 25, 30]


def test_job_file_is_read_as_it_is(tmp_path):
    file = tmp_path / "Job.m3inp"
    file.write_text(
        "<Camera$0$intrinsic>=<101;102;0;1;2;3;4;5;6;7>\n"
        "<Camera$1$intrinsic>=<201;202;0;1;2;3;4;5;6;7>\n"
        "<Extrinsic$parameters>=<1;2;3;4;5;6>\n"
        "<Shape>=<2;False;4;0;0;9;0;9;9;0;9;5;5>\n"
        "<Shape>=<1;True;72;833;549;405;395>\n"
    )
    calibration, circles = read_job(file)
    assert circles == ((72, 833, 549),)
    camera = calibration.cam1
    assert camera.distortion.tolist() == [1, 2, 4, 5, 3]  # as OpenCV orders them
    assert calibration.translation.tolist() == [1, 2, 3]
    assert calibration.rotation.tolist() == [4, 5, 6]


def test_mask_lies_between_the_notches():
    inside = mask((1000, 1200), ((1100, 500, 300), (100, 500, 300)))
    assert inside[500, 600] and not inside[500, 380] and inside[500, 420]
    assert inside[100, 200] and not inside[100, 100]


def test_register_finds_the_shift(tmp_path):
    """Of a notched sheet, whose strain is largest at the narrowest row."""

    def notched(p):
        return abs(p[:, 0]) < 7 + 0.02 * p[:, 1] ** 2

    def moves(p):
        a = np.exp(-((p[:, 0] ** 2 + p[:, 1] ** 2) / 30))
        return np.c_[-0.02 * p[:, 0] * a, 0.1 * p[:, 1] * a]

    x, y = np.meshgrid(np.arange(-9, 9.1, 0.3), np.arange(9, -9.1, -0.3))
    p = np.c_[x.ravel(), y.ravel()]
    outside = ~notched(p).reshape(x.shape)
    a = np.exp(-((x**2 + y**2) / 30))
    f = {
        "c12": 0.02 * x * y / 15 * a,
        "c21": -0.1 * y * x / 15 * a,
        "c22": 1 + 0.1 * a * (1 - y**2 / 15),
    }
    for name, grid in {"X": x, "Y": y, **{f"F/{k}/0": v for k, v in f.items()}}.items():
        file = tmp_path / f"{name}.csv"
        file.parent.mkdir(parents=True, exist_ok=True)
        np.savetxt(file, np.where(outside, np.nan, grid), delimiter=",")
    (tmp_path / "steps.csv").write_text("step,prepared,table_7\n40,1,1\n")

    u, v = np.meshgrid(np.arange(-9.5, 9.6, 0.25), np.arange(-9.5, 9.6, 0.25))
    points = np.c_[u.ravel(), v.ravel()]
    points = points[notched(points)]
    shift, facts = register(points + [0.7, -0.4], moves(points), tmp_path, 40)
    assert shift == pytest.approx([0.7, -0.4], abs=0.02)
    assert min(facts["correlation_F22_shear"]) > 0.99


def test_turn_moves_the_rows_by_its_angle():
    x, y = np.meshgrid(np.arange(5.0), -np.arange(4.0))
    axes = turn(0.02)
    a, b = np.einsum("ij,jrc->irc", axes, np.array([x, y]))
    assert row_angle(x, y) == pytest.approx(0)
    assert row_angle(a, b) == pytest.approx(0.02)
