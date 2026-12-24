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
    Hill,
    Located,
    Ludwik,
    Material,
    Mesh,
    Yld2000,
    read_results,
    shape_functions,
    solve,
    write_input,
)
from mesh import Cut, Sheet, mesh
from noise import subset_weights
from specimen import SHAPES, grid, grid_of, material_of, width_at
from umat import Umat, compiler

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


# The published fit of DN-45-3, reference/papers/README.md.
DC04 = dict(e=2e5, nu=0.3, y0=174.3, k=504.4, n=0.51, s22=176.7, s33=190.5, s12=106.3)
ISOTROPIC = DC04 | dict(s22=174.3, s33=174.3, s12=174.3 / 3**0.5)
STRONG = DC04 | dict(s22=140.0, s33=230.0, s12=80.0)
PULLS = [0, 30, 45, 60, 90]

needs_fortran = pytest.mark.skipif(
    not Path(compiler()).exists(), reason="no Fortran compiler, set FC"
)
needs_hill = pytest.mark.skipif(
    not os.environ.get("CCX_HILL"), reason="CCX_HILL is not a CalculiX with umat_hill.f"
)


@pytest.fixture(scope="module")
def hill_umat(tmp_path_factory):
    source = Path(__file__).parent / "umat_hill.f"
    return Umat(source, tmp_path_factory.mktemp("umat"))


@needs_fortran
@pytest.mark.parametrize("pull", PULLS)
@pytest.mark.parametrize("material", [DC04, STRONG], ids=["dc04", "strong"])
def test_tangent_of_the_hill_umat(hill_umat, pull, material):
    constants = Hill(**material, angle=90 - pull, s13=90.0, s23=120.0).constants()
    check_tangent(hill_umat, constants, pull)


def check_tangent(umat, constants, seed):
    """All six components, against central differences, from states on a random path."""
    random = np.random.default_rng(seed)
    stress, state, worst, plastic = np.zeros(6), np.zeros(1), 0.0, 0
    for _ in range(40):
        increment = 1.5e-3 * random.normal(size=6)
        _, after, tangent = umat.update(constants, stress, state, increment)
        difference = np.empty((6, 6))
        for j in range(6):
            step = np.zeros(6)
            step[j] = 1e-8
            ahead, behind = (
                umat.update(constants, stress, state, increment + s)[0]
                for s in (step, -step)
            )
            difference[:, j] = (ahead - behind) / 2e-8
        assert np.allclose(tangent, tangent.T, atol=1e-6 * abs(tangent).max())
        worst = max(worst, abs(tangent - difference).max() / abs(difference).max())
        plastic += after[0] > state[0]
        stress, state, _ = umat.update(constants, stress, state, increment)
    print(f"largest error of the tangent: {worst:.1e}, {plastic} plastic steps")
    assert plastic > 20 and worst < 1e-6


@needs_fortran
@pytest.mark.parametrize("pull", PULLS)
def test_yield_and_strain_ratio_of_the_hill_umat(hill_umat, pull):
    """Tension along y until p = 0.02: the closed form of Hill48 for the angle."""
    material = Hill(**DC04, angle=90 - pull)
    a = np.radians(pull)
    c, s = np.cos(a) ** 2, np.sin(a) ** 2
    r22, r12 = (material.y0 / material.s22) ** 2, (material.y0 / material.s12) ** 2
    two_h = 1 + r22 - (material.y0 / material.s33) ** 2
    ratio = (c**2 + r22 * s**2 - two_h * c * s + r12 * c * s) ** -0.5
    constants = material.constants()
    stress, state = np.zeros(6), np.zeros(1)
    # Stress controlled: solve for the strain which gives tension along y.
    for p in np.linspace(0, 0.02, 21):
        target = np.zeros(6)
        target[1] = ratio * (material.y0 + material.k * p**material.n) + 1e-3
        strain = np.zeros(6)
        for _ in range(200):
            new, after, d = hill_umat.update(constants, stress, state, strain)
            if abs(new - target).max() < 1e-8:
                break
            strain += np.linalg.solve(d, target - new)
        else:
            pytest.fail("tension not reached")
        elastic = np.array([-0.3, 1, -0.3, 0, 0, 0]) * (target[1] - stress[1]) / 2e5
        flow, (stress, state) = strain - elastic, (new, after)
    assert np.isclose(state[0], 0.02, rtol=1e-3)
    # Width over thickness, against the r-value of Hill48.
    g, h = 1 - two_h / 2, two_h / 2
    f, n = r22 - h, r12 / 2
    expected = (h + (2 * n - f - g - 4 * h) * c * s) / (f * s + g * c)
    assert np.isclose(flow[0] / flow[2], expected, rtol=1e-6)


@needs_hill
def test_isotropic_hill_is_von_mises(tmp_path, monkeypatch):
    """Against *PLASTIC of the packaged algorithm, on a notched specimen."""
    monkeypatch.setenv("CCX", os.environ["CCX_HILL"])
    model = mesh(Sheet(12, 20, [Cut(-6, 1, 3, 3), Cut(6, -1, 2, 2)]), 1.2, 0.6)
    pull = 0.4 * (np.arange(1, 21) / 20) ** 1.5
    options = dict(stress=True, substeps=4, threads=2)
    ludwik = Ludwik(**{k: ISOTROPIC[k] for k in ("e", "nu", "y0", "k", "n")})
    hill = Hill(**ISOTROPIC, angle=37)
    a, b = (
        solve(model, "CPS8R", 1.5, m, pull, tmp_path / name, **options)
        for name, m in (("plastic", ludwik), ("umat", hill))
    )
    force = abs(b.force / a.force - 1).max()
    stress = b.stress - a.stress
    rms, largest = np.sqrt((stress**2).mean()), abs(stress).max()
    print(f"force {force:.2%}, stress {rms:.3f} RMS, {largest:.2f} MPa at most")
    assert force < 1e-3 and rms < 0.3 and largest < 5


def prescribed(folder, nodal, material, model, ccx):
    """CalculiX with all in-plane displacements given, (steps, nodes, 2). Results."""
    folder.mkdir(parents=True, exist_ok=True)
    write_input(
        folder / "job.inp", model, "CPS8R", 0.01, material, nodal[:, 0, 0], True
    )
    text = (folder / "job.inp").read_text()
    head, rest = text.split("*AMPLITUDE, NAME=PULL\n")
    points, rest = rest[rest.index("*TIME POINTS") :].split("*STEP")
    amplitudes, fixed = "", ""
    for i, k in np.ndindex(len(model.nodes), 2):
        amplitudes += f"*AMPLITUDE, NAME=A{i}X{k}\n0., 0.\n"
        amplitudes += "".join(
            f"{t + 1}., {u:.12g}\n" for t, u in enumerate(nodal[:, i, k])
        )
        fixed += f"*BOUNDARY, AMPLITUDE=A{i}X{k}\n{i + 1}, {k + 1}, {k + 1}, 1.\n"
    step = f", NLGEOM, INC=100000\n*STATIC\n1., {len(nodal)}., 1e-6, 1.\n{fixed}"
    output = rest[rest.index("*NODE PRINT") :]
    (folder / "job.inp").write_text(
        head + amplitudes + points + "*STEP" + step + output
    )
    with open(folder / "ccx.log", "w") as log:
        subprocess.run([ccx, "-i", "job"], cwd=folder, stdout=log, check=True)
    assert material.SIGN in (folder / "ccx.log").read_text()
    return read_results(folder, model, 0.01, len(nodal))


@needs_hill
@needs_fortran
@pytest.mark.parametrize("pull", PULLS)
def test_material_axes_turn_with_the_material(tmp_path, hill_umat, pull):
    material = Hill(**DC04, angle=90 - pull)
    turned_element(tmp_path, hill_umat, material, os.environ["CCX_HILL"])


def turned_element(tmp_path, umat, material, ccx):
    """One element stretched and sheared while it turns by 60 degrees, without symmetry.
    The stress is that of the plane stress update of ln U in fixed axes, turned by R."""
    model, steps = square().quadratic(), 240
    f = np.empty((steps, 2, 2))
    for t in range(steps):
        a = np.radians(60) * (t + 1) / steps
        turn = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        u = np.array([[-0.02, 0.03], [0.03, 0.06]]) * ((t + 1) / steps) ** 1.5
        values, vectors = np.linalg.eigh(u)
        f[t] = turn @ vectors @ np.diag(np.exp(values)) @ vectors.T
    nodal = np.einsum("tij,nj->tni", f - np.eye(2), model.nodes)
    # One increment per load step: in between, nodes would leave the arc of the turn.
    results = prescribed(tmp_path, nodal, material, model, ccx)
    stress, state, old = np.zeros(3), np.zeros(1), np.zeros((2, 2))
    errors = []
    for t in range(steps):
        values, vectors = np.linalg.eigh(f[t].T @ f[t])
        log_u = vectors @ np.diag(0.5 * np.log(values)) @ vectors.T
        r = f[t] @ vectors @ np.diag(values**-0.5) @ vectors.T
        d = log_u - old
        increment = [d[0, 0], d[1, 1], 2 * d[0, 1]]
        constants = material.constants()
        stress, state, _ = umat.plane_stress(constants, stress, state, increment)
        old = log_u
        s = r @ np.array([[stress[0], stress[2]], [stress[2], stress[1]]]) @ r.T
        errors.append(results.stress[t, 0] - [s[0, 0], s[1, 1], s[0, 1]])
    worst = abs(np.array(errors)).max()
    print(f"turned by 60 degrees: {worst:.3f} MPa of {abs(results.stress).max():.0f}")
    assert worst < 0.01


@needs_ccx
def test_a_missing_umat_is_reported(tmp_path):
    if os.environ.get("CCX") == os.environ.get("CCX_HILL"):
        pytest.skip("CCX has the UMAT")
    with pytest.raises(SystemExit, match="umat_hill|failed"):
        material = Hill(**DC04, angle=45)
        solve(square().quadratic(), "CPS8R", 1.5, material, [0.001], tmp_path)


# ------------------------------------------------------------- umat_yld2000.f

LAW = dict(e=2e5, nu=0.3, y0=164.0, k=459.0, n=0.43)
# The 2020 paper, and an extreme set.
YLD_DC04 = LAW | dict(alphas=[1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010])
YLD_EXTREME = LAW | dict(
    alphas=[1.45, 0.60, 0.55, 1.30, 0.80, 1.40, 0.70, 1.25], exponent=8.0
)
YLD_MISES = LAW | dict(alphas=[1.0] * 8, exponent=2.0)

needs_yld2000 = pytest.mark.skipif(
    not os.environ.get("CCX_YLD2000"),
    reason="CCX_YLD2000 is not a CalculiX with umat_yld2000.f",
)


@pytest.fixture(scope="module")
def yld2000_umat(tmp_path_factory):
    source = Path(__file__).parent / "umat_yld2000.f"
    return Umat(source, tmp_path_factory.mktemp("umat"))


@needs_fortran
@pytest.mark.parametrize("pull", PULLS)
@pytest.mark.parametrize(
    "material", [YLD_DC04, YLD_EXTREME, YLD_MISES], ids=["dc04", "extreme", "mises"]
)
def test_tangent_of_the_yld2000_umat(yld2000_umat, pull, material):
    constants = Yld2000(**material, angle=90 - pull, s13=90.0, s23=120.0).constants()
    check_tangent(yld2000_umat, constants, pull)


@needs_fortran
@pytest.mark.parametrize("exponent", [2.0, 4.0])
def test_isotropic_yld2000_is_isotropic_hill_in_three_dimensions(
    yld2000_umat, hill_umat, exponent
):
    """Stress of all six components with pressure, so not only plane stress. With exponent
    2 and 4 the isotropic criterion is von Mises."""
    material = Yld2000(**YLD_MISES | dict(exponent=exponent), angle=37)
    shear = LAW["y0"] / 3**0.5
    hill = Hill(**LAW, s22=LAW["y0"], s33=LAW["y0"], s12=shear, angle=-20)
    random = np.random.default_rng(1)
    a, b = [(np.zeros(6), np.zeros(1))] * 2
    worst = 0.0
    for _ in range(60):
        increment = 1.5e-3 * random.normal(size=6)
        a = yld2000_umat.update(material.constants(), *a[:2], increment)
        b = hill_umat.update(hill.constants(), *b[:2], increment)
        worst = max(worst, abs(a[0] - b[0]).max())
    print(f"largest difference {worst:.1e} MPa, p {a[1][0]:.3f}")
    assert a[1][0] > 0.05 and worst < 1e-5 and np.isclose(a[1][0], b[1][0], rtol=1e-9)


@needs_fortran
def test_pressure_has_no_effect_on_the_yld2000_umat(yld2000_umat):
    constants = Yld2000(**YLD_DC04, angle=30).constants()
    increment = np.array([3e-3, -1e-3, -1e-3, 2e-3, 5e-4, -7e-4])
    pressure = np.array([400.0, 400, 400, 0, 0, 0])
    alone, p, _ = yld2000_umat.update(constants, np.zeros(6), [0.0], increment)
    pressed, q, _ = yld2000_umat.update(constants, pressure, [0.0], increment)
    assert p[0] > 1e-3 and np.isclose(p[0], q[0], rtol=1e-9)
    assert np.allclose(pressed - alone, pressure, atol=1e-7)


@needs_yld2000
def test_isotropic_yld2000_is_von_mises(tmp_path, monkeypatch):
    """Against *PLASTIC, on a notched specimen, as `test_isotropic_hill_is_von_mises`."""
    monkeypatch.setenv("CCX", os.environ["CCX_YLD2000"])
    model = mesh(Sheet(12, 20, [Cut(-6, 1, 3, 3), Cut(6, -1, 2, 2)]), 1.2, 0.6)
    pull = 0.4 * (np.arange(1, 21) / 20) ** 1.5
    options = dict(stress=True, substeps=4, threads=2)
    a = solve(model, "CPS8R", 1.5, Ludwik(**LAW), pull, tmp_path / "a", **options)
    for exponent in (2.0, 4.0):
        material = Yld2000(**YLD_MISES | dict(exponent=exponent), angle=37)
        folder = tmp_path / f"{exponent}"
        b = solve(model, "CPS8R", 1.5, material, pull, folder, **options)
        force = abs(b.force / a.force - 1).max()
        stress = b.stress - a.stress
        rms, largest = np.sqrt((stress**2).mean()), abs(stress).max()
        print(
            f"{exponent}: force {force:.2%}, {rms:.3f} RMS, {largest:.2f} MPa at most"
        )
        assert force < 1e-3 and rms < 0.3 and largest < 5


@needs_yld2000
@needs_fortran
@pytest.mark.parametrize("pull", PULLS)
def test_yld2000_axes_turn_with_the_material(tmp_path, yld2000_umat, pull):
    material = Yld2000(**YLD_DC04, angle=90 - pull)
    turned_element(tmp_path, yld2000_umat, material, os.environ["CCX_YLD2000"])
