"""uv run --project scripts/dic --with pytest pytest scripts/dic"""

import argparse
from dataclasses import replace

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from camera import record
from image_statistics import noise, statistics
from look import REALISTIC, Look, add_options, printed, read_options
from render import look_pattern, speckle_pattern
from static_noise import outline, rest, sheet

CORNERS = np.array([[30, 30], [330, 230]], float)


def test_the_default_look_is_the_ideal_pattern():
    parser = argparse.ArgumentParser()
    add_options(parser)
    assert read_options(parser.parse_args([])) == Look()
    assert read_options(parser.parse_args(["--realistic"])) == REALISTIC
    one = parser.parse_args(["--realistic", "--blur", "1", "--levels", "20", "90"])
    assert read_options(one) == replace(REALISTIC, blur=1.0, levels=(20.0, 90.0))
    old, new = speckle_pattern(CORNERS), look_pattern(CORNERS, Look())
    assert np.array_equal(old.texture, new.texture) and (old.x0, old.y0) == (27, 27)
    images = np.ones((2, 3, 4))
    assert Look().lit(images) is images


def test_light_is_a_plane_through_the_centre():
    lit = Look(light=(0.1, -0.2)).lit(np.full((2, 1, 11, 21), 100.0))
    assert lit[1, 0, 5, 10] == pytest.approx(100)
    assert lit[0, 0, 5, [0, 20]] == pytest.approx([90, 110])
    assert lit[0, 0, [0, 10], 10] == pytest.approx([120, 80])


def test_share_of_ink_and_scatter_of_brightness():
    plain = printed((600, 700), 2, Look(white=0.3, levels=(20, 150)), 1)
    assert set(np.unique(plain)) == {20, 150}
    assert (plain == 150).mean() == pytest.approx(0.3, abs=0.001)
    grainy = printed((600, 700), 2, Look(white=0.3, levels=(20, 150), grain=0.5), 1)
    paint = grainy[plain == 150] / 150
    assert paint.min() >= 0.49 and paint.max() <= 1.51
    # Even odds: a standard deviation of 1 / sqrt(3) of the limit.
    assert paint.std() == pytest.approx(0.5 / np.sqrt(3), rel=0.05)
    again = printed((600, 700), 2, Look(white=0.3, levels=(20, 150), grain=0.5), 1)
    assert np.array_equal(grainy, again)


def test_realistic_statistics():
    """Those of the static images of 2018, means of both cameras."""
    texture = printed((1600, 1600), 2, REALISTIC, 3).astype(float)
    pixels = gaussian_filter(texture, 2 * REALISTIC.blur)
    pixels = pixels.reshape(800, 2, 800, 2).mean((1, 3))
    s = statistics(pixels, np.ones(pixels.shape, bool))
    assert s.mean == pytest.approx(70.4, rel=0.03)
    assert s.middle == pytest.approx(0.40, abs=0.03)
    assert s.gradient / s.mean == pytest.approx(0.29, rel=0.07)
    assert s.half_width == pytest.approx(2.57, rel=0.05)
    assert s.speckle == pytest.approx(4.89, rel=0.03)
    assert s.blobs == pytest.approx(0.234, rel=0.15)
    assert s.ring == pytest.approx(0.546, rel=0.1)


def test_vibration_moves_the_image_and_keeps_the_noise():
    grey = gaussian_filter(printed((400, 500), 1, REALISTIC, 1).astype(float), 1)

    def image(seed, vibration, size=(0.5, 0.04)):
        return record(grey, size, np.random.default_rng(seed), vibration).astype(float)

    assert np.abs(image(1, 1e-9) - image(1, 0.0)).max() <= 1
    found = noise(np.array([image(s, 0.05) for s in range(12)]))
    assert found.shift == pytest.approx(0.05, rel=0.4)
    assert found.b == pytest.approx(0.04, rel=0.06)


def test_static_noise_removes_the_motion():
    x, y = (v.ravel() for v in np.mgrid[-1:1:9j, -1:1:7j])
    left = rest(0.3 - 0.01 * y, -0.2 + 0.01 * x, x, y, affine=False)
    assert np.allclose(left, 0)
    stretched = 0.02 * x, 0 * x
    assert np.abs(rest(*stretched, x, y, affine=False)).max() > 0.01
    assert np.allclose(rest(*stretched, x, y, affine=True), 0)


def test_virtual_sheet_faces_the_camera_and_has_two_notches():
    nodes, elements = sheet()
    a, b, c, d = np.moveaxis(nodes[elements], 1, 0)
    p, q = c - a, d - b
    area = p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0]
    assert (area > 0).all()
    assert area.sum() / 2 == pytest.approx(2232 * 2096 - np.pi * 545**2, rel=1e-3)


def test_outline_of_an_unevenly_lit_specimen():
    grey = np.full((300, 400), 3.0)
    grey[:, 50:350] = 80 * (1 - 0.3 * np.linspace(-1, 1, 300))[:, None]
    grey[100:110, 100:110] = 20  # a dark speckle is no hole
    columns = np.flatnonzero(outline(grey)[150])
    assert abs(columns[0] - 50) <= 5 and abs(columns[-1] - 349) <= 5
    assert outline(grey)[105, 105]
