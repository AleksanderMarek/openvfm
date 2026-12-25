"""The interface for Python: uv run --project python pytest python

The solver has its own tests in Rust. These check that arrays, names and errors pass
between the two languages.
"""

import ast
from enum import EnumType
from pathlib import Path

import numpy as np
import pytest

import vfm_rust as vfm

ELASTICITY = {"youngs_modulus": 200_000, "poisson_ratio": 0.3}


@pytest.fixture
def test():
    """Displacements of a made-up strip with a notch: x, y, ux, uy in mm."""
    x, y = np.meshgrid(np.arange(20) * 0.5, -np.arange(40) * 0.5)
    x[(x - 9.5) ** 2 + (y + 8) ** 2 < 9] = np.nan
    time = np.linspace(0.1, 1, 12)[:, None, None]
    middle = np.tanh((y + 10) / 4) * (1 + 0.03 * x)
    uy = time * (0.02 * y + 0.12 * middle)
    ux = time * (-0.012 * x + 0.002 * y - 0.01 * x / np.cosh((y + 10) / 4) ** 2)
    return x, y, ux, uy


def balanced(fields, material, parameters, **settings):
    """The problem whose force balances the uniform field for these parameters."""
    without = fields.problem(np.zeros(12), **ELASTICITY, **settings)
    force = without.residuals(parameters, material)
    return fields.problem(force, **ELASTICITY, **settings)


def test_from_displacements_to_parameters(test):
    fields = vfm.deformation(*test, thickness=1.5)
    assert fields.f.shape == (12, 40, 20, 2, 2)
    # F12 = dux/dy and F21 = duy/dx, which differ here; no fit has a bias for the former.
    inside = np.isfinite(fields.x)
    dux_dy, duy_dx = fields.f[-1, ..., 0, 1][inside], fields.f[-1, ..., 1, 0][inside]
    assert abs(np.median(dux_dy) - 0.002) < 5e-4 and np.ptp(duy_dx) > 5e-3
    material = vfm.Material(vfm.YieldCriterion.VON_MISES, vfm.HardeningLaw.LUDWIK)
    truth = {"Y0": 174.0, "K": 504.0, "n": 0.51}
    problem = balanced(fields, material, truth)
    bounds = {"lower": {"n": 0.05}, "upper": {"n": 1}}
    fit = vfm.identify(problem, material, [300, 1000, 0.6], **bounds)
    assert fit.converged and list(fit.parameters) == material.names
    assert fit.values == pytest.approx(list(truth.values()), rel=1e-5)
    # The same through arrays of Python.
    grids = (fields.x, fields.y, fields.area)
    force = -fields.problem(np.zeros(12), **ELASTICITY).residuals(truth, material)
    again = vfm.Problem.large_deformation(fields.f, *grids, -force, **ELASTICITY)
    assert np.array_equal(
        again.residuals(fit.values, material), problem.residuals(fit.values, material)
    )
    # And with sensitivity-based fields, which this force does not balance.
    problem.set_fields(vfm.VirtualFields.TOTAL_SBVF, mesh=(5, 8))
    problem.update_fields(truth, material)
    assert problem.jacobian(truth, material).shape == (12 * 3, 3)


def test_hill48_from_three_angles(test):
    fields = vfm.deformation(*test, thickness=1.5)
    material = vfm.Material(vfm.YieldCriterion.HILL48)
    truth = [180, 1500, 160, 210, 95]
    problems = [balanced(fields, material, truth, material_angle=a) for a in (0, 45, 90)]
    bounds = {"lower": [80, 10, 80, 80, 45], "upper": [400, 5000, 400, 400, 250]}
    fit = vfm.identify(problems, material, [200, 1000, 200, 200, 115], **bounds)
    assert fit.converged and fit.values == pytest.approx(truth, rel=1e-4)
    # From docs/conventions.md: the pull at 30 degrees to the rolling direction.
    ratio = material.yield_stress_ratio(truth, [0, 30, 90])
    assert 180 * ratio == pytest.approx([180, 177.56, 160], abs=0.01)


def test_wrong_input(test):
    x, y, ux, uy = test
    with pytest.raises(ValueError, match=r"uy must have the shape \[steps, 40, 20"):
        vfm.deformation(x, y, ux, uy[:, 1:], thickness=1.5)
    with pytest.raises(TypeError, match="ux is a masked array"):
        vfm.deformation(x, y, np.ma.masked_invalid(ux), uy, thickness=1.5)
    with pytest.raises(vfm.VfmError, match="no displacement at step 3"):
        lost = ux.copy()
        lost[3, 5, 5] = np.nan
        vfm.deformation(x, y, lost, uy, thickness=1.5)
    fields = vfm.deformation(x, y, ux, uy, thickness=1.5)
    with pytest.raises(vfm.VfmError, match="force and strain time steps differ"):
        fields.problem(np.ones(5), **ELASTICITY)
    problem, material = fields.problem(np.ones(12), **ELASTICITY), vfm.Material()
    with pytest.raises(KeyError, match="needs Y0, H, not 'K'"):
        vfm.identify(problem, material, {"Y0": 200, "K": 500})
    with pytest.raises(vfm.VfmError, match="Y0 must be positive"):
        problem.stress([-200, 500], material)
    problem.set_fields(vfm.VirtualFields.TOTAL_SBVF)
    with pytest.raises(ValueError, match="update_fields"):
        problem.residuals([200, 500], material)
    with pytest.raises(RuntimeError, match="twice in the list"):
        vfm.identify([problem, problem], material, [200, 500])


def test_every_member_of_every_enum(test):
    strip = {"thickness": 1.5}
    fields = vfm.deformation(*test, **strip)
    problem = fields.problem(np.ones(12), **ELASTICITY)
    material = vfm.Material()
    for criterion in vfm.YieldCriterion:
        assert vfm.Material(criterion).criterion is criterion
    for law in vfm.HardeningLaw:
        assert vfm.Material(hardening=law).hardening is law
    for method in vfm.StrainMethod:
        vfm.deformation(*test, **strip, method=method)
    for window in vfm.GaussianWindow:
        vfm.deformation(*test, **strip, window=window)
    for formulation in vfm.Formulation:
        fields.problem(np.ones(12), **ELASTICITY, formulation=formulation)
    for unloading in vfm.Unloading:
        fields.problem(np.ones(12), **ELASTICITY, unloading=unloading)
    for kind in vfm.VirtualFields:
        problem.set_fields(kind)
    for rule in vfm.UpdateRule:
        vfm.identify(problem, material, [200, 500], update=rule, max_evaluations=2)


def test_strings_of_the_enums(test):
    by_string = vfm.Material("hill48", "swift")
    assert by_string == vfm.Material(
        vfm.YieldCriterion.HILL48, vfm.HardeningLaw.SWIFT
    )
    assert by_string.hardening is vfm.HardeningLaw.SWIFT and by_string.hardening == "swift"
    fields = vfm.deformation(*test, thickness=1.5)
    problem = fields.problem(np.ones(12), **ELASTICITY)
    wrong = {
        "criterion": lambda: vfm.Material("mises"),
        "hardening": lambda: vfm.Material(hardening="ludvik"),
        "method": lambda: vfm.deformation(*test, thickness=1.5, method="plane"),
        "window": lambda: vfm.deformation(*test, thickness=1.5, window="centered"),
        "formulation": lambda: fields.problem([1], **ELASTICITY, formulation="finite"),
        "unloading": lambda: fields.problem([1], **ELASTICITY, unloading="no"),
        "fields": lambda: problem.set_fields("sbvf"),
        "update": lambda: vfm.identify(problem, vfm.Material(), [200, 500], update="all"),
    }
    for argument, call in wrong.items():
        with pytest.raises(ValueError, match=rf"{argument} must be .* strings '"):
            call()
    # The stub lists the strings of each enum for type checkers.
    stub = ast.parse((Path(vfm.__file__).parent / "__init__.pyi").read_text())
    listed = [
        (node.left.id, ast.literal_eval(node.right.slice))
        for node in ast.walk(stub)
        if isinstance(node, ast.BinOp) and isinstance(node.right, ast.Subscript)
        if ast.unparse(node.right.value) == "Literal" and isinstance(node.left, ast.Name)
    ]
    enums = {n for n in vfm.__all__ if isinstance(getattr(vfm, n), EnumType)}
    assert {name for name, _ in listed} == enums
    for name, strings in listed:
        strings = {strings} if isinstance(strings, str) else set(strings)
        assert strings == set(getattr(vfm, name))


def test_numbers_and_their_words(test):
    """The expected F, at one point of the last step, is that of the version before these
    arguments changed (commit d52ad6e), where `keep` was bending="keep"."""
    x, y, ux, uy = test
    time = np.linspace(0.1, 1, 24)[:, None, None]
    rng = np.random.default_rng(1)
    middle = np.tanh((y + 10) / 4) * (1 + 0.03 * x)
    uy = time * (0.02 * y + 0.12 * middle) + rng.normal(0, 5e-4, (24, *x.shape))
    ux = time * -0.012 * x + rng.normal(0, 5e-4, (24, *x.shape))
    uz = time * 0.002 * (x - 5) ** 2 + time * 0.0003 * (y + 10) ** 3 / 10

    def f(**options):
        return vfm.deformation(x, y, ux, uy, thickness=1.5, **options).f[-1, 20, 3].ravel()

    expected = {
        "default": [0.9909371865, 4.9840343e-06, 4.0395845e-06, 1.0484933567],
        "none": [0.9879720443, 7.378449136e-04, 9.836170475e-04, 1.0510036156],
        "keep": [0.9880435987, 5.4486034e-06, 4.5041535e-06, 1.0488167025],
    }
    close = {"rel": 1e-8, "abs": 1e-12}
    assert f(uz=uz) == pytest.approx(expected["default"], **close)
    assert f(smoothing=vfm.Smoothing.NONE) == pytest.approx(expected["none"], **close)
    keep = f(uz=uz, bending_correction=vfm.BendingCorrection.NONE)
    assert keep == pytest.approx(expected["keep"], **close)
    # The order which the stub shows is that of the solver.
    stub = ast.parse((Path(vfm.__file__).parent / "__init__.pyi").read_text())
    function = next(n for n in stub.body if getattr(n, "name", "") == "deformation")
    defaults = dict(zip([a.arg for a in function.args.kwonlyargs], function.args.kw_defaults))
    order = ast.literal_eval(defaults["bending_correction"])
    assert np.array_equal(f(uz=uz), f(uz=uz, bending_correction=order))
    assert not np.array_equal(f(uz=uz), f(uz=uz, bending_correction=order - 1))
    assert np.array_equal(f(), f(smoothing=None, modes=vfm.Modes.ALL))
    for wrong, error in [
        ({"bending_correction": None}, TypeError),
        ({"bending_correction": "keep"}, ValueError),
        ({"bending_correction": 1}, ValueError),
        ({"smoothing": "no"}, ValueError),
        ({"modes": "automatic"}, ValueError),
        ({"modes": 0}, ValueError),
    ]:
        name = next(iter(wrong))
        with pytest.raises(error, match=rf"{name} must be .* strings '"):
            f(**wrong)
