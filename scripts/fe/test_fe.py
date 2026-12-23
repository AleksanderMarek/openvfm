"""uv run --project scripts/fe --with pytest pytest scripts/fe

The tests which run CalculiX are skipped if `ccx` is neither on the PATH nor in CCX."""

import os
import shutil

import numpy as np
import pytest
from fe import CORNERS, MIDDLES, Located, Material, Mesh, shape_functions, solve
from mesh import Cut, Sheet, mesh
from noise import subset_weights
from specimen import SHAPES, grid

needs_ccx = pytest.mark.skipif(
    not (os.environ.get("CCX") or shutil.which("ccx")),
    reason="CalculiX is not installed",
)


def square() -> Mesh:
    nodes = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    return Mesh(nodes, np.array([[0, 1, 2, 3]]), np.array([0, 1]), np.array([3, 2]), 0)


def test_shape_functions():
    corners_and_middles = np.r_[CORNERS, MIDDLES]
    for count in (4, 8):
        values, _ = shape_functions(corners_and_middles[:count], count)
        assert np.allclose(values, np.eye(count))
        at, step = np.array([[0.3, -0.6]]), 1e-6
        _, derivatives = shape_functions(at, count)
        for k in range(2):
            ahead, behind = at.copy(), at.copy()
            ahead[0, k] += step
            behind[0, k] -= step
            difference = (
                shape_functions(ahead, count)[0] - shape_functions(behind, count)[0]
            )
            assert np.allclose(difference / (2 * step), derivatives[..., k])


def test_mesh_and_values_between_nodes():
    sheet = SHAPES["hole-notches"].sheet
    model = mesh(sheet, 1.0, 0.4)
    ends = model.nodes[model.bottom], model.nodes[model.top]
    assert np.allclose(ends[0][:, 1], -sheet.height / 2) and np.allclose(
        ends[1][:, 1], sheet.height / 2
    )
    x, y, pitch = grid(sheet.width, 22.0, 0.5)
    points = np.stack([x.ravel(), y.ravel()], 1)
    located = Located(model, points)
    outside = np.zeros(len(points), bool)
    for cut in sheet.cuts:
        outside |= np.hypot(points[:, 0] - cut.x, points[:, 1] - cut.y) < cut.rx
    # Apart from points within the error of a parabola for an arc.
    assert (located.inside == ~outside).mean() > 0.998
    assert np.isclose(x.shape[1] * pitch, sheet.width)

    linear = np.array([[0.01, 0.02], [-0.03, 0.04]])
    nodal = (model.nodes @ linear.T)[None]
    assert np.allclose(
        located.displacement(nodal)[0], points[located.inside] @ linear.T
    )
    assert np.allclose(located.gradient(nodal)[0], linear)


def test_notch_which_divides_the_sheet():
    with pytest.raises(ValueError, match="divide"):
        mesh(Sheet(4, 20, [Cut(0, 0, 3, 3)]), 1.0, 0.5)


def test_noise_of_overlapping_subsets():
    weights = subset_weights(np.ones((9, 9), bool), 21, 8)
    covariance = (weights @ weights.T).toarray()
    middle = 4 * 9 + 4
    assert np.isclose(covariance[middle, middle], 1)
    # Measured on images with independent noise: 0.33, and 0.02 two points apart.
    assert np.isclose(covariance[middle, middle + 1], 0.33, atol=0.01)
    assert abs(covariance[middle, middle + 2]) < 0.05
    assert covariance[middle, middle + 3] == 0
    assert covariance[0, 0] > 1  # cut by two edges


@needs_ccx
@pytest.mark.parametrize("element", ["CPS4", "CPS8R"])
def test_uniaxial_tension(tmp_path, element):
    model = square() if element == "CPS4" else square().quadratic()
    material, stretch = Material(), 1 + np.array([0.0005, 0.002, 0.05])
    results = solve(
        model, element, 1.5, material, stretch - 1, tmp_path, stress=True, substeps=10
    )
    strain = np.log(stretch)
    stress = np.minimum(
        material.e * strain,
        (material.y0 + material.h * strain) / (1 + material.h / material.e),
    )
    # CalculiX hardens in Kirchhoff stress, which is up to 0.06% larger here.
    assert np.allclose(results.stress[:, 0, :, 1], stress[:, None], rtol=1e-3)
    across = np.exp(
        -(material.nu * stress / material.e + 0.5 * (strain - stress / material.e))
    )
    assert np.allclose(results.displacement[:, 1, 0], across - 1, rtol=1e-3)
    assert np.allclose(results.force, 1.5 * across**2 * stress, rtol=1e-3)
