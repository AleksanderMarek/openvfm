"""uv run --project scripts/fe --with pytest pytest scripts/fe

The tests which run CalculiX are skipped if `ccx` is neither on the PATH nor in CCX."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from fe import (
    CORNERS,
    MIDDLES,
    Located,
    Ludwik,
    Material,
    Mesh,
    shape_functions,
    solve,
)
from mesh import Cut, Sheet, mesh
from noise import subset_weights
from specimen import SHAPES, grid, grid_of, material_of, width_at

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


def test_region_of_the_2017_paper_and_values_between_centroids():
    shape = SHAPES["paper-2017"]
    # Circles of radius 10 mm with their centres 4.5 mm inside the edges.
    assert np.isclose(width_at(shape.sheet, 0), 16)
    width = width_at(shape.sheet, shape.roi / 2)
    assert np.isclose(width, 2 * (18 - np.sqrt(10**2 - 7.5**2)))
    x, y, pitch = grid_of(width, shape.roi, 30, 20)
    assert x.shape == (20, 30)
    assert np.isclose(x[0, -1] + pitch[0] / 2, width / 2)
    assert np.isclose(y[-1, 0] + pitch[1] / 2, shape.roi / 2)

    model = mesh(shape.sheet, 1.0, 0.5)
    located = Located(model, np.stack([x.ravel(), y.ravel()], 1))
    assert 0.7 < located.inside.mean() < 1
    # Linear strain is exact between centroids.
    px, py = model.nodes.T
    nodal = 1e-3 * np.stack([px * py, px**2 - py**2], 1)[None]
    x, y = located.points[located.inside].T
    expected = 1e-3 * np.stack(
        [np.stack([y, x], -1), np.stack([2 * x, -2 * y], -1)], -2
    )
    found = located.interpolated_from_centroids(nodal)[0]
    assert np.allclose(found, expected, atol=1e-5)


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
    assert np.allclose(results.stress[:, 0, :, 1], stress[:, None], rtol=1e-3)
    across = np.exp(
        -(material.nu * stress / material.e + 0.5 * (strain - stress / material.e))
    )
    assert np.allclose(results.displacement[:, 1, 0], across - 1, rtol=1e-3)
    assert np.allclose(results.force, 1.5 * across**2 * stress, rtol=1e-3)


@needs_ccx
def test_small_strain_ignores_the_change_of_shape(tmp_path):
    material, strain = Material(), np.array([0.0005, 0.002, 0.05])
    results = solve(
        square().quadratic(),
        "CPS8R",
        1.5,
        material,
        strain,
        tmp_path,
        stress=True,
        substeps=10,
        small_strain=True,
    )
    stress = np.minimum(
        material.e * strain,
        (material.y0 + material.h * strain) / (1 + material.h / material.e),
    )
    assert np.allclose(results.stress[:, 0, :, 1], stress[:, None], rtol=1e-5)
    # On the undeformed section, which at 5% is 5% larger than the deformed one.
    assert np.allclose(results.force, 1.5 * stress, rtol=1e-5)
    across = -material.nu * stress / material.e
    across -= 0.5 * (strain - stress / material.e)
    assert np.allclose(results.displacement[:, 1, 0], across, rtol=1e-4)


@needs_ccx
def test_clamped_ends_do_not_contract(tmp_path):
    model = square().refined().quadratic()
    free, clamped = (
        solve(model, "CPS8R", 1.0, Material(), [0.0005], tmp_path / name, clamped=held)
        for name, held in (("free", False), ("clamped", True))
    )
    assert np.ptp(free.displacement[0, model.bottom, 0]) > 1e-4
    for end in (model.bottom, model.top):
        assert np.allclose(clamped.displacement[0, end, 0], 0)
    assert clamped.force[0] > 1.001 * free.force[0]


@pytest.mark.parametrize("n", [0.1, 0.3, 0.51, 0.9, 1.0])
def test_ludwik_table_is_close_to_the_law(n):
    material = Ludwik(n=n)
    table = material.table()
    stress, strain = table.T
    assert np.array_equal(table[0], [material.y0, 0])
    assert strain[-1] == material.LAST and (np.diff(strain) > 0).all()
    assert strain[1] >= material.FIRST and len(table) <= material.ROWS
    # As CalculiX sees it: between the points, and with the digits of the input file.
    lines = material.cards().split("*PLASTIC\n")[1].splitlines()
    assert max(len(v.strip()) for line in lines for v in line.split(",")) <= 20
    stress, strain = np.array([line.split(",") for line in lines], float).T
    p = np.r_[0, np.geomspace(max(strain[1], 1e-14), material.LAST, 200_000)]
    below = material.yield_stress(p) - np.interp(p, strain, stress)
    # A small n needs more than 200 rows.
    allowed = material.TOLERANCE if n > 0.5 else 0.07
    assert below.min() > -1e-6 and below.max() <= 1.001 * allowed


@needs_ccx
@pytest.mark.parametrize("k, n", [(500, 0.2), (900, 0.3), (600, 0.45)])
def test_small_exponents_converge_to_the_law(tmp_path, k, n):
    """With more than 200 rows CalculiX failed, and with plastic strains of 1e-23 it
    returned 1.6 times the force at first yield."""
    material = Ludwik(k=k, n=n)
    plastic = np.array([1e-6, 1e-3, 0.02])
    stress = material.yield_stress(plastic)
    strain = stress / material.e + plastic
    results = solve(
        square().quadratic(),
        "CPS8R",
        1.5,
        material,
        np.expm1(strain),
        tmp_path,
        substeps=4,
    )
    across = -material.nu * stress / material.e - plastic / 2
    assert np.allclose(results.force, 1.5 * stress * np.exp(2 * across), rtol=2e-3)


def test_ludwik_with_exponent_1_is_linear():
    curve = Ludwik(e=200500, y0=210, k=1600, n=1)
    assert np.allclose(curve.table(), [[210, 0], [210 + 1600 * curve.LAST, curve.LAST]])
    assert np.isclose(Material().h * 2.0 + Material().y0, curve.table()[-1, 0])


def test_laws_take_their_own_parameters_only():
    none = dict.fromkeys(["e", "nu", "y0", "h", "k", "n"])
    assert material_of("linear", none) == Material(200500, 0.3, 210, 1600)
    assert material_of("ludwik", none) == Ludwik(200000, 0.3, 174, 504, 0.51)
    assert material_of("ludwik", none | {"n": 0.2, "e": 7e4}) == Ludwik(e=7e4, n=0.2)
    with pytest.raises(ValueError, match="--h is not for ludwik"):
        material_of("ludwik", none | {"h": 1600})
    with pytest.raises(ValueError, match="--k, --n is not for linear"):
        material_of("linear", none | {"k": 500, "n": 0.5})
    with pytest.raises(ValueError, match="0 < n <= 1"):
        material_of("ludwik", none | {"n": 1.2})


@needs_ccx
@pytest.mark.parametrize("material", [Ludwik(), Material(y0=1000)], ids=["ludwik", "J"])
def test_hardening_is_in_cauchy_stress(tmp_path, material):
    """At 1000 MPa, J - 1 is 0.2%, so hardening in Kirchhoff stress would show."""
    yields_at = material.y0 / material.e
    # Just after yield too, where the slope of the Ludwik table is 40 times E.
    after = yields_at + np.array([5e-6, 1e-4, 1e-3, 0.02, 0.1])
    strain = np.r_[0.5 * yields_at, after]
    results = solve(
        square().quadratic(),
        "CPS8R",
        1.5,
        material,
        np.expm1(strain),
        tmp_path,
        stress=True,
        substeps=100,
    )
    found = results.stress[:, 0, :, 1].mean(1)
    plastic = strain - found / material.e
    if isinstance(material, Ludwik):
        law = material.yield_stress(np.maximum(plastic, 0))
    else:
        law = material.y0 + material.h * plastic
    expected = np.where(strain < yields_at, material.e * strain, law)
    error = abs(found / expected - 1)
    assert error[:5].max() < 2e-4
    # CalculiX overstates plastic strain a little, the more the larger its increments.
    assert error[5] < 1e-3
    # The stress printed is force over deformed section.
    across = 1 + results.displacement[:, 1, 0]
    assert np.allclose(results.force, 1.5 * across**2 * found, rtol=1e-5)


@needs_ccx
@pytest.mark.parametrize("law", ["linear", "ludwik"])
def test_the_law_is_recorded(tmp_path, law):
    script = Path(__file__).parent / "specimen.py"
    command = [
        sys.executable,
        script,
        "--width",
        "4",
        "--height",
        "6",
        "--cut",
        "0,0,1",
    ]
    command += [
        "--size",
        "1.5",
        "--size-at-cuts",
        "0.8",
        "--roi",
        "4",
        "--pitch",
        "0.5",
    ]
    command += ["--steps", "2", "--pull", "0.02", "--threads", "1"]
    command += ["--output", tmp_path / "out", "--exact", tmp_path / "exact"]
    if law == "ludwik":
        command += ["--hardening", "ludwik", "--n", "0.4"]
    subprocess.run(command, check=True)
    for folder in ("out", "exact"):
        found = json.loads((tmp_path / folder / "model.json").read_text())["material"]
        assert (
            found
            == {
                "linear": {
                    "hardening": law,
                    "e": 200500,
                    "nu": 0.3,
                    "y0": 210,
                    "h": 1600,
                },
                "ludwik": {
                    "hardening": law,
                    "e": 2e5,
                    "nu": 0.3,
                    "y0": 174,
                    "k": 504,
                    "n": 0.4,
                },
            }[law]
        )
