"""Without CalculiX: displacements are given by formulas."""

import numpy as np
from boundary import outline_points, to_outline
from convergence import curve_change, parts
from fe import Located
from mesh import Cut, Sheet, mesh
from specimen import polar

SHEET = Sheet(10.0, 12.0, [Cut(0, 0, 2, 2), Cut(5, 2, 1.5, 1.5)])


def test_distance_from_the_outline():
    model = mesh(SHEET, 1.0, 0.4)
    x, y = outline_points(model).T
    at_side = np.isclose(np.abs(x), 5)
    at_hole = np.abs(np.hypot(x, y) - 2) < 2e-3
    at_notch = np.abs(np.hypot(x - 5, y - 2) - 1.5) < 2e-3
    assert (at_side | at_hole | at_notch).all()
    assert at_side.any() and at_hole.any() and at_notch.any()
    # Next to the hole, to a side, and to the lower end, which does not count.
    points = np.array([[0, 2.5], [-4.3, 0], [0, -5.9]])
    assert np.allclose(to_outline(model, points), [0.5, 0.7, 3.9], atol=0.01)


def test_parts_of_a_difference_in_strain():
    coarse, fine = mesh(SHEET, 1.5, 0.8), mesh(SHEET, 0.5, 0.2)
    points = np.random.default_rng(1).uniform(-4.5, 4.5, (400, 2))
    points = points[Located(coarse, points).inside & Located(fine, points).inside]

    def wave(at):
        return 1e-3 * np.stack([np.sin(at[:, 1]), np.sin(1.5 * at[:, 0])], 1)

    # The same displacements at the nodes: only the elements differ.
    between, nodes = parts(coarse, wave(coarse.nodes), fine, wave(fine.nodes), points)
    assert np.abs(nodes).max() < 0.1 * np.abs(between).max()
    # Even strain, which elements with curved sides hold exactly too, and more in one.
    even = np.array([[1e-3, 5e-4], [0.0, 3e-3]])
    extra = np.array([[0.0, 0.0], [0.0, 2e-3]])
    between, nodes = parts(
        coarse, coarse.nodes @ (even + extra), fine, fine.nodes @ even, points
    )
    assert np.abs(between).max() < 1e-9
    whole = [polar(np.eye(2) + g.T)[1, 1] for g in (even + extra, even)]
    assert np.allclose(nodes[:, 1], whole[0] - whole[1], atol=1e-9)


def test_change_of_the_flow_curve_keeps_its_sign():
    assert np.isclose(curve_change([210, 1600], [210, 1600], 0.05), 0)
    assert np.isclose(curve_change([210, 1520], [210, 1600], 0.05), -100 * 4 / 290)
    assert curve_change([212, 1600], [210, 1600], 0.05) > 0
