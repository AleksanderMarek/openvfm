"""uv run --project scripts/dic --with pytest pytest scripts/dic"""

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter, shift

from camera import record
from image_statistics import noise, specimen, statistics
from render import speckle_pattern

SHAPE = 500, 700


def sheet(low=40.0, high=160.0, slopes=(0.0, 0.0), speckle=5.0) -> np.ndarray:
    """A speckled sheet with a border of 30 pixels, blurred, lit unevenly."""
    corners = np.array([[30, 30], [670, 470]], float)
    pattern = speckle_pattern(corners, speckle, 1, (low, high))
    grey = np.zeros(SHAPE)
    grey[30:470, 30:670] = pattern.texture[3:443, 3:643]
    y, x = np.mgrid[: SHAPE[0], : SHAPE[1]]
    light = 1 + slopes[0] * (2 * x / 699 - 1) + slopes[1] * (2 * y / 499 - 1)
    return gaussian_filter(grey, 1.0) * light


def test_specimen_is_found_inside_its_edges():
    mask = specimen(sheet(), 20)
    rows, columns = np.nonzero(mask)
    assert abs(rows.min() - 50) <= 5 and abs(columns.max() - 649) <= 5
    # Dark speckles make no holes.
    assert mask[60:440, 60:640].all()


def test_statistics_of_a_known_pattern():
    s = statistics(sheet(slopes=(0.1, -0.2)))
    assert s.light == pytest.approx([0.1, -0.2], abs=0.01)
    assert s.light_left < 0.02
    even = statistics(sheet(speckle=7.0))
    assert s.speckle == pytest.approx(5.0, abs=0.2)
    assert even.speckle == pytest.approx(7.0, abs=0.3)
    assert even.percentiles[0] >= 40 and even.percentiles[-1] <= 160
    # A sine of amplitude 50 and wavelength 19.7 pixels along x.
    x = np.arange(SHAPE[1])
    wave = np.broadcast_to(100 + 50 * np.sin(2 * np.pi * x / 19.7), SHAPE)
    wave = statistics(wave, np.ones(SHAPE, bool))
    assert wave.gradient == pytest.approx(50 * 2 * np.pi / 19.7 / 2, rel=0.03)
    assert wave.middle == pytest.approx(1 / 3, abs=0.03)


def test_noise_curve_is_separated_from_vibration():
    grey, random = sheet(), np.random.default_rng(1)
    a, b, motion = 0.6, 0.04, 0.05
    moves = motion * random.standard_normal((8, 2))
    still = [record(grey, (a, b), random) for _ in moves]
    moving = [record(shift(grey, m), (a, b), random) for m in moves]
    for images, size in ((still, 0.0), (moving, motion)):
        n = noise(np.array(images, float))
        # Rounding adds 1/12. White noise lies on the line, so its slope is found well.
        assert n.a == pytest.approx(a + 1 / 12, abs=0.15)
        assert n.b == pytest.approx(b, rel=0.05)
        assert n.steep == pytest.approx(1, abs=0.03)
        assert abs(n.neighbours) < 0.01
        assert n.shift == pytest.approx(size, abs=0.005 + 0.4 * size)
    # The motion doubles the variance and more at medium grey levels, before the fit.
    at = np.argmin(np.abs(np.array(n.grey) - 100))
    assert n.before[at] > 1.3 * n.variance[at]


def test_correlated_noise_is_reported():
    random = np.random.default_rng(2)
    grey = sheet()
    images = [grey + gaussian_filter(random.normal(size=SHAPE), 0.7) for _ in range(5)]
    assert noise(np.array(images)).neighbours > 0.3
