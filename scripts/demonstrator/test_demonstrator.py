"""uv run --project scripts/demonstrator --with pytest pytest scripts/demonstrator

Without CalculiX and pyvale; `run.py --quick` tests the whole chain."""

import subprocess

import numpy as np
import pytest
import run
from checks import (
    STRIP,
    largest,
    outline,
    reconstruct,
    section_forces,
    strain_of_meshes,
    strip_data,
    strip_force,
    yield_stress,
)
from fe import Mesh
from report import correlation, fill, read_fit, without_motion

S = run.read_settings()
TRUTH = [S["truth"][name] for name in ("y0", "k", "n")]
E, NU = S["elastic"]["youngs_modulus"], S["elastic"]["poisson_ratio"]


def test_settings_can_be_changed_but_not_invented():
    changed = run.read_settings(
        changes=["truth.n=0.3", "noise.seeds=[7]", "truth.y0=200"]
    )
    assert changed["truth"]["n"] == 0.3 and changed["noise"]["seeds"] == [7]
    assert isinstance(changed["truth"]["y0"], float)
    assert run.read_settings(quick=True)["fe"]["steps"] < S["fe"]["steps"]
    assert "quick" not in S
    for wrong in ("truth.m=1", "nothing=1", "truth.n=a b"):
        with pytest.raises(SystemExit):
            run.read_settings(changes=[wrong])


def test_only_exact_f_has_a_limit_on_the_flow_curve():
    for quick in (False, True):
        limits = run.read_settings(quick=quick)["tolerances"]
        assert [name for name in limits if name.startswith("curve")] == ["curve_exact"]
        assert "repeat" in limits


def test_the_copy_with_another_force_keeps_everything_else(tmp_path):
    for name in ("Ux", "Uy", "Uz"):
        (tmp_path / "dic" / name).mkdir(parents=True)
    for name in ("X.csv", "Y.csv"):
        (tmp_path / "dic" / name).write_text("0\n")
    (tmp_path / "dic/FGlob.csv").write_text("100\n200\n")
    run.spoil_force(tmp_path / "dic", tmp_path / "spoilt", 1.05)
    found = {path.name for path in (tmp_path / "spoilt").iterdir()}
    assert found == {path.name for path in (tmp_path / "dic").iterdir()}
    assert (tmp_path / "spoilt/FGlob.csv").read_text() == "105\n210\n"


def test_realistic_settings_change_only_the_images():
    real = run.read_settings(realistic=True)
    assert real["images"].pop("look") == "realistic"
    assert real["noise"].pop("vibration") > 0 and real["noise"]["b"] > S["noise"]["b"]
    assert real["images"] == S["images"] and real["tolerances"] == S["tolerances"]
    assert "look" not in S["images"] and "vibration" not in S["noise"]
    small = run.read_settings(quick=True, realistic=True)
    assert small["noise"]["seeds"] == [1] and small["images"]["look"] == "realistic"


def test_second_stress_update_in_uniaxial_tension_with_rotation():
    plastic = np.r_[0.0, 0.0, np.linspace(0.001, 0.1, 40)]
    stress = np.where(plastic > 0, yield_stress(TRUTH, plastic), 0.5 * TRUTH[0])
    along, across = stress / E + plastic, -NU * stress / E - plastic / 2
    turn = np.linspace(0, 0.4, len(plastic))
    c, s = np.cos(turn), np.sin(turn)
    rotation = np.array([[c, -s], [s, c]]).transpose(2, 0, 1)
    stretch = np.zeros((len(plastic), 2, 2))
    stretch[:, 0, 0], stretch[:, 1, 1] = np.exp(across), np.exp(along)
    f = (rotation @ stretch)[:, None]
    found, p, p22 = reconstruct(S, TRUTH, f)
    assert np.allclose(found[:, 1, 0], stress, atol=1e-6)
    assert np.allclose(found[:, [0, 2], 0], 0, atol=1e-6)
    assert np.allclose(p[:, 0], plastic, atol=1e-10)
    # Force on the undeformed section, whose y component turns with the strip.
    assert np.allclose(p22[:, 0], stress * np.exp(2 * across) * c, atol=1e-6)


def test_force_of_the_strip_by_hand():
    area = STRIP[0] * S["specimen"]["thickness"]
    small = 1e-4 * STRIP[1]
    assert np.isclose(strip_force(S, small), E * 1e-4 * area, rtol=2e-4)
    stress = yield_stress(TRUTH, 0.05)
    pull = STRIP[1] * np.expm1(stress / E + 0.05)
    across = -NU * stress / E - 0.025
    assert np.isclose(strip_force(S, pull), stress * area * np.exp(2 * across))


def test_outline_and_section_force_of_a_homogeneous_state():
    y = np.array([-12.0, -2.5, 2.5, 12.0])
    left, right = outline(S["specimen"]["cuts"], 24.0, y)
    assert np.allclose(left[[0, 2]], [-12, -6.5]) and np.allclose(
        right[[1, 3]], [7.5, 12]
    )
    with pytest.raises(SystemExit):
        outline(["0,0,2"], 24.0, y)

    x, y = np.meshgrid((np.arange(48) - 23.5) * 0.5, (np.arange(30) - 14.5) * 0.5)
    left, right = outline(S["specimen"]["cuts"], 24.0, y[:, 0])
    outside = (x < left[:, None]) | (x > right[:, None])
    f, stress = np.zeros((4, *x.shape)), np.zeros((3, *x.shape))
    f[0], f[3], stress[1] = 0.98, 1.05, 200.0
    f[:, outside] = np.nan
    _, forces = section_forces(S, x, y, f, stress)
    volume = np.exp((1 - 2 * NU) / E * 200)
    assert np.allclose(forces, volume * 200 / 1.05 * (right - left) * 1.5)


def test_strain_of_two_meshes_near_the_outline_and_inside():
    # One square of 10 mm, held and pulled at its ends, so its outline is two sides.
    nodes = np.array([[-5.0, -5], [5, -5], [5, 5], [-5, 5]])
    mesh = Mesh(
        nodes, np.array([[0, 1, 2, 3]]), np.array([0, 1]), np.array([2, 3]), 0
    ).quadratic()
    x, y = np.meshgrid(np.arange(-4.75, 5, 0.5), np.arange(-4.75, 5, 0.5))
    first = np.zeros((3, *x.shape))
    second = first + np.array([1e-6, 2e-6, 3e-6])[:, None, None]
    second[1, np.abs(x) > 4] = -8e-6
    # A point which only one mesh has.
    second[:, 0, 0] = np.nan
    found = strain_of_meshes(x, y, first, second, mesh, 1.0)
    assert found["near"]["points"] == 4 * 20 - 1
    assert found["inside"]["points"] == 16 * 20
    assert np.allclose(found["inside"]["rms"], [1e-6, 2e-6, 3e-6])
    assert np.allclose(found["near"]["rms"], [1e-6, 8e-6, 3e-6])
    assert np.isclose(found["all"]["max"][1], 8e-6)


def test_scatter_without_motion():
    x, y = (v.ravel() for v in np.mgrid[0:9:40j, 0:7:30j])
    noise = np.random.default_rng(1).normal(size=(4, 3, x.size))
    moved = noise + 5 + 2 * x - y
    assert np.allclose(without_motion(moved, x, y), 1, atol=0.03)


def test_numbers_in_the_template():
    numbers = {"a": {"b": [1.23456, 2]}, "n": 7}
    assert fill("{{a.b.0:.2f}} {{n}} {{a.b.1}}", numbers) == "1.23 7 2"
    with pytest.raises(KeyError):
        fill("{{missing}}", numbers)


def test_correlation_of_dependent_columns():
    at = np.linspace(0, 1, 50)[:, None]
    work = {
        "internal": at,
        "d residual / d a": at,
        "d residual / d b": at + 0.01 * at**2,
    }
    assert correlation(work, [1.0, 1.0])[0, 1] < -0.99


def test_a_stage_runs_only_if_something_changed(tmp_path, monkeypatch):
    ran = []

    def stage(name):
        def work(s, out):
            """Writes a file."""
            ran.append(name)
            (out / name).mkdir()
            (out / name / "file").write_text(str(s[name]))

        return run.Stage(work, (name,), (), (name,))

    monkeypatch.setattr(run, "WORK", {"a": stage("a"), "b": stage("b")})
    monkeypatch.setattr(run.subprocess, "run", lambda *_, **__: None)

    def stages(a=1, b=1, first=None):
        ran.clear()
        run.run_stages({"a": a, "b": b}, tmp_path, first)
        return "".join(ran)

    assert stages() == "ab"
    assert stages() == ""
    assert stages(b=2) == "b"
    assert stages(a=2, b=2) == "ab"
    assert stages(a=2, b=2, first="b") == "b"
    (tmp_path / "a/file").write_text("changed by hand")
    assert stages(a=2, b=2) == "a"
    (tmp_path / "b/file").unlink()
    assert stages(a=2, b=2) == "b"


@pytest.mark.skipif(not run.BINARY.exists(), reason="needs cargo build --release")
def test_the_solver_returns_the_truth_from_a_strip_made_by_hand(tmp_path):
    strip_data(S, tmp_path / "strip")
    command = [
        run.BINARY,
        tmp_path / "strip",
        "--hardening",
        "ludwik",
        "--repeats",
        "1",
    ]
    command += ["--youngs-modulus", str(E), "--poisson-ratio", str(NU)]
    subprocess.run([*command, "--write", tmp_path / "fit"], check=True, stdout=-3)
    fit = read_fit(tmp_path / "fit")
    assert fit.failed == 0 and largest(fit.params, TRUTH, (1e-3, 0.1)) < 1e-3
