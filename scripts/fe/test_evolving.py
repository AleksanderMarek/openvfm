"""`umat_evolving.f` against `evolving.py`, which computes the same in another way, and
against curves of tension and equibiaxial tension which go into the alphas."""

import os
from pathlib import Path

import numpy as np
import pytest
from evolving import EvolvingYld2000, alphas_from, equivalent, properties, update
from fe import Mesh, Yld2000, solve
from test_fe import prescribed, square
from umat import Umat, compiler

LAW = dict(e=2e5, nu=0.3, y0=164.0, k=459.0, n=0.43)
FIXED = [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010]
# Stress ratios 0, 45, 90, equibiaxial; r 0, 45, 90; equibiaxial strain ratio: made up, and
# stronger than those of a real sheet.
STRAINS = [0.01, 0.03, 0.08]
TARGETS = np.array(
    [
        [1, 1.08, 1.04, 1.05, 2.3, 1.7, 2.4, 1.0],
        [1, 1.05, 1.02, 1.15, 1.9, 1.4, 2.1, 0.8],
        [1, 1.02, 0.98, 1.25, 1.5, 1.1, 1.7, 0.7],
    ]
)
CCX = os.environ.get("CCX_EVOLVING")

needs_fortran = pytest.mark.skipif(
    not Path(compiler()).exists(), reason="no gfortran, see umat.py"
)
needs_ccx = pytest.mark.skipif(
    not CCX, reason="CCX_EVOLVING is not a CalculiX with umat_evolving.f"
)


def evolving(angle: float, **more) -> EvolvingYld2000:
    alphas = [alphas_from(t, FIXED).tolist() for t in TARGETS]
    return EvolvingYld2000(**LAW, strains=STRAINS, alphas=alphas, angle=angle, **more)


def umat(name: str, folder: Path) -> Umat:
    return Umat(Path(__file__).parent / name, folder)


@needs_fortran
def test_constant_alphas_are_the_fixed_material(tmp_path):
    """All six components, against `umat_yld2000.f`."""
    a = EvolvingYld2000(**LAW, strains=[0.001, 0.1], alphas=[FIXED, FIXED], angle=37)
    b = Yld2000(**LAW, alphas=FIXED, angle=37)
    new, old = umat("umat_evolving.f", tmp_path), umat("umat_yld2000.f", tmp_path)
    random = np.random.default_rng(1)
    x, y = [(np.zeros(6), np.zeros(1), None)] * 2
    for _ in range(60):
        increment = 1.5e-3 * random.normal(size=6)
        x = new.update(a.constants(), *x[:2], increment)
        y = old.update(b.constants(), *y[:2], increment)
        assert np.allclose(x[0], y[0], atol=1e-6) and np.allclose(x[2], y[2], atol=1)
    assert x[1][0] > 0.05


@needs_fortran
def test_tangent(tmp_path):
    """Against central differences, on a random path through all knots."""
    constants = evolving(30, s13=90.0, s23=120.0).constants()
    function, random = umat("umat_evolving.f", tmp_path), np.random.default_rng(2)
    stress, state, worst = np.zeros(6), np.zeros(1), 0.0
    for _ in range(80):
        increment = 1.5e-3 * random.normal(size=6)
        difference = [
            function.update(constants, stress, state, increment + s)[0]
            - function.update(constants, stress, state, increment - s)[0]
            for s in 1e-8 * np.eye(6)
        ]
        stress, state, tangent = function.update(constants, stress, state, increment)
        error = tangent - np.array(difference).T / 2e-8
        worst = max(worst, abs(error).max() / abs(tangent).max())
    print(f"largest error {worst:.1e}, p {state[0]:.3f}")
    assert state[0] > STRAINS[-1] and worst < 1e-5


@needs_fortran
def test_stress_update_against_python(tmp_path):
    material, random = evolving(0), np.random.default_rng(3)
    function = umat("umat_evolving.f", tmp_path)
    a, b = (np.zeros(3), np.zeros(1)), (np.zeros((1, 3)), np.zeros(1))
    worst = 0.0
    for _ in range(80):
        increment = 2e-3 * random.normal(size=3)
        a = function.plane_stress(material.constants(), *a, increment)[:2]
        b = update(material, *b, increment[None])
        worst = max(worst, abs(a[0] - b[0][0]).max())
    print(f"largest difference {worst:.1e} MPa, p {a[1][0]:.3f}")
    assert a[1][0] > STRAINS[-1] and worst < 1e-5


def one_element(folder: Path, material, stretch) -> np.ndarray:
    """A free square pulled along y, or along x and y, by the packaged elements: results."""
    corners = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    mesh = Mesh(corners, np.array([[0, 1, 2, 3]]), np.array([0, 1]), np.array([2, 3]), 0)
    return solve(
        mesh.quadratic(), "CPS8R", 1.0, material, stretch, folder, stress=True, substeps=4
    )


@needs_ccx
@pytest.mark.parametrize("pull", [0, 45, 90])
def test_tension_returns_the_curve(tmp_path, monkeypatch, pull):
    """One element: stress at equal plastic work is the ratio which went in, and the width
    strain follows r. The expected curve is integrated from the ratios, without alphas."""
    monkeypatch.setenv("CCX", CCX)
    material = evolving(90 - pull)
    steps = 200
    found = one_element(tmp_path, material, 0.15 * np.arange(1, steps + 1) / steps)
    stress = found.stress[:, 0, :, 1].mean(1)
    # A pull at 45 degrees also shears the element, so the width strain is that of ln V.
    u = found.displacement
    f = np.eye(2) + np.stack([u[:, 1] - u[:, 0], u[:, 3] - u[:, 0]], -1)
    values, vectors = np.linalg.eigh(f @ np.swapaxes(f, 1, 2))
    across = (vectors[:, 0] ** 2 * 0.5 * np.log(values)).sum(1)
    along = np.log(1 + 0.15 * np.arange(1, steps + 1) / steps)
    # p and strains by plastic work: Y dp = s de.
    p = np.r_[0, np.geomspace(1e-7, 0.3, 40001)]
    values = properties(material.at(p))
    column = {0: 0, 45: 1, 90: 2}[pull]
    ratio, r = values[:, column], values[:, 4 + column]
    curve = ratio * material.flow_stress(p)
    middle = lambda v: (v[1:] + v[:-1]) / 2
    de = np.diff(p) / middle(ratio)
    plastic = np.r_[0, np.cumsum(de)]
    width = np.r_[0, np.cumsum(-de * middle(r / (1 + r)))]
    e = plastic + curve / material.e
    expected = np.interp(along, e, curve)
    narrow = np.interp(along, e, width - material.nu * curve / material.e)
    error = abs(stress / expected - 1)[along > 0.003].max()
    print(f"{pull}: stress {error:.2%}, width {1e6 * abs(across - narrow).max():.0f}e-6")
    assert error < 2e-3 and abs(across - narrow).max() < 2e-4


@needs_ccx
def test_equibiaxial_tension_returns_the_curve(tmp_path):
    """One element with the strains which equal stresses must give by the ratios which went
    in: both stresses are the equibiaxial curve, and there is no shear."""
    material = evolving(0)
    p = np.r_[0, np.geomspace(1e-7, 0.4, 40001)]
    values = properties(material.at(p))
    ratio, rb = values[:, 3], values[:, 7]
    curve = ratio * material.flow_stress(p)
    middle = lambda v: (v[1:] + v[:-1]) / 2
    thinning = np.diff(p) / middle(ratio)  # Y dp = s (de1 + de2)
    elastic = (1 - material.nu) * curve / material.e
    parts = middle(1 / (1 + rb)), middle(rb / (1 + rb))
    e = [elastic + np.r_[0, np.cumsum(part * thinning)] for part in parts]
    last = 0.12
    at = np.linspace(e[0][0], last, 401)
    strain = np.stack([at, np.interp(at, *e)], -1)
    model = square().quadratic()
    nodal = (np.exp(strain) - 1)[:, None] * model.nodes
    found = prescribed(tmp_path, nodal, material, model, CCX).stress[:, 0].mean(1)
    expected = np.interp(at, e[0], curve)
    error = abs(found[:, :2] / expected[:, None] - 1)[5:].max()
    print(f"equibiaxial: {error:.2%} in stress, shear {abs(found[:, 2]).max():.1e} MPa")
    assert error < 3e-3 and abs(found[:, 2]).max() < 1e-3


def test_equivalent_stress_of_the_isotropic_material():
    """Exponent 6 and all alphas 1: tension, and shear by the closed form."""
    assert np.isclose(equivalent(np.ones(8), np.array([0.6, 0.8, np.sqrt(0.48)])), 1.4)
    shear = ((2**6 + 2) / 2) ** (1 / 6)
    assert np.isclose(equivalent(np.ones(8), np.array([0, 0, 1.0])), shear)
