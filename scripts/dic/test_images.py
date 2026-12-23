"""uv run --project scripts/dic --with pytest pytest scripts/dic"""

import json

import cv2
import numpy as np
import pytest

import known_displacements as known
from camera import TYPICAL_NOISE, record
from dic import Job
from render import Pattern, render, speckle_pattern

SHAPE = 50, 80


def ramp() -> Pattern:
    """Grey level x + 2 y at pixel (x, y)."""
    x, y = 2 + np.arange(151) / 2, 2 + np.arange(91) / 2
    return Pattern(x + 2 * y[:, None], 2.0, 2.0, 2)


@pytest.mark.parametrize("nodes_per_element", [4, 8])
@pytest.mark.parametrize("clockwise", [False, True])
def test_ramp_moves_with_the_nodes(nodes_per_element, clockwise):
    nodes = np.array([[5, 6], [70, 6], [70, 45], [5, 45]], float)
    nodes = np.r_[nodes, (nodes + np.roll(nodes, -1, 0)) / 2][:nodes_per_element]
    order = [0, 3, 2, 1, 7, 6, 5, 4] if clockwise else range(8)
    elements = np.array([list(order)[:nodes_per_element]])
    # Shifts, and a stretch of 10% along x about x = 5.
    moves = np.zeros((3, len(nodes), 2))
    moves[1] = 0.3, -0.2
    moves[2, :, 0] = 0.1 * (nodes[:, 0] - 5)
    images = render(nodes, elements, moves, ramp(), SHAPE, blur=0.0, background=7.0)
    y, x = np.mgrid[: SHAPE[0], : SHAPE[1]].astype(float)
    inside = np.s_[10:40, 10:65]
    for image, expected in zip(
        images, (x + 2 * y, x - 0.3 + 2 * (y + 0.2), 5 + (x - 5) / 1.1 + 2 * y)
    ):
        assert np.abs(image - expected)[inside].max() < 1e-9
        assert image[0, 0] == 7


def test_mixed_orientations_are_refused():
    nodes = np.array([[0, 0], [9, 0], [9, 9], [0, 9], [18, 0], [18, 9]], float)
    elements = np.array([[0, 1, 2, 3], [1, 2, 5, 4]])
    with pytest.raises(ValueError, match="orientation"):
        render(nodes, elements, np.zeros((1, 6, 2)), ramp(), SHAPE)


def test_shift_and_stretch():
    """Riley agrees with exact integration, and DIC finds the displacement."""
    pattern = speckle_pattern(known.NODES)
    shifts = np.array([[0, 0], [0.3, 0.7], [0, 0]])
    stretches = np.array([[0, 0], [0, 0], [0.01, -0.003]])
    moves = stretches[:, None] * (known.NODES - known.CENTRE) + shifts[:, None]
    drawn = render(known.NODES, known.ELEMENTS, moves, pattern, known.SHAPE)
    exact = [
        known.exact_image(pattern, 0.5, *c, fine=32) for c in zip(shifts, stretches)
    ]
    different = (drawn - np.array(exact))[(slice(None), *known.INSIDE)]
    assert np.sqrt((different**2).mean()) < 0.3
    errors = known.errors(drawn, shifts, stretches, threads=2)
    assert np.isfinite(errors).all()
    assert np.abs(errors.mean((2, 3))).max() < 0.0015
    assert errors.std((2, 3)).max() < 0.004


def test_camera_noise():
    levels = np.array([20.0, 100.0, 220.0])
    grey = np.broadcast_to(levels[:, None, None], (3, 500, 500))
    a, b = TYPICAL_NOISE
    noisy = record(grey, (a, b), np.random.default_rng(1)).astype(float)
    assert noisy.mean((1, 2)) == pytest.approx(levels, abs=0.02)
    # Rounding to whole grey levels adds a variance of 1 / 12.
    assert noisy.var((1, 2)) == pytest.approx(a + b * levels + 1 / 12, rel=0.02)
    again = record(grey, (a, b), np.random.default_rng(1))
    assert np.array_equal(noisy, again)
    other = record(grey, (a, b), np.random.default_rng(2)).astype(float)
    both = np.corrcoef((noisy - grey).ravel(), (other - grey).ravel())
    assert abs(both[0, 1]) < 0.01


def test_rounding_and_clipping():
    grey = np.array([[-3.0, 0.4, 99.6, 254.7, 300.0]])
    assert record(grey).tolist() == [[0, 0, 100, 255, 255]]
    assert record(grey).dtype == np.uint8


def test_job_of_rendered_images(tmp_path):
    region = np.zeros((40, 60), bool)
    region[5:30, 10:50] = True
    cv2.imwrite(str(tmp_path / "mask.png"), region.astype(np.uint8) * 255)
    setup = {"mm_per_pixel": 0.02, "seed": [30, 15]}
    (tmp_path / "setup.json").write_text(json.dumps(setup))
    job = Job.rendered(tmp_path)
    assert np.array_equal(job.mask(region.shape), region)
    assert (job.mm_per_pixel, job.seed, job.subset, job.step) == (0.02, (30, 15), 21, 8)
