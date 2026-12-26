"""uv run --project scripts/demonstrator --with pytest pytest scripts/demonstrator

Without data, CalculiX and pyvale; `run.py --quick` tests the whole chain."""

import re
import subprocess

import numpy as np
import pytest
import run
from checks import (
    Model,
    curve_error,
    largest,
    log_strain,
    outline,
    reconstruct,
    section_forces,
    strip_data,
    yield_stress,
)
from report import correlation, fill, read_fit, rounded_down, without_motion

S = run.read_settings()
TRUTH = [S["truth"][name] for name in ("y0", "k", "n")]
E, NU = S["elastic"]["youngs_modulus"], S["elastic"]["poisson_ratio"]
WIDTH = S["specimen"]["width"]


def test_settings_can_be_changed_but_not_invented():
    changed = run.read_settings(changes=["truth.n=0.3", "measure.seeds=[7]"])
    assert changed["truth"]["n"] == 0.3 and changed["measure"]["seeds"] == [7]
    assert isinstance(run.read_settings(changes=["truth.y0=200"])["truth"]["y0"], float)
    assert "quick" not in S and "tests" not in S
    for wrong in ("truth.m=1", "nothing=1", "every=2", "truth.n=a b"):
        with pytest.raises(SystemExit):
            run.read_settings(changes=[wrong])


def test_only_another_material_or_specimen_needs_a_new_model():
    assert not S["new_model"]
    assert not run.read_settings(changes=["noise.a=2"])["new_model"]
    assert run.read_settings(changes=["specimen.pull=2"])["new_model"]
    assert run.read_settings(new_model=True)["new_model"]


def test_a_quick_run_takes_fewer_steps_of_the_same_test():
    quick, new = (run.read_settings(quick=True, new_model=v) for v in (False, True))
    steps, every = S["fe"]["steps"], quick["every"]
    assert every > 1 and quick["fe"]["steps"] == steps and new["every"] == 1
    # A new model has the same pulls at its fewer steps.
    kept = np.arange(every, steps + 1, every) / steps
    assert np.allclose(kept, np.arange(1, new["fe"]["steps"] + 1) / new["fe"]["steps"])


def test_only_exact_data_have_limits():
    assert set(S["limits"]) == {
        "curve_exact", "curve_strip", "stress", "fe_sections", "fe_fields",
    }  # fmt: skip


def test_a_missing_dataset_says_how_to_get_it(tmp_path):
    with pytest.raises(SystemExit, match="download.py --parts von_mises fe_models"):
        run.check_dataset(tmp_path)


def test_links_to_every_second_step(tmp_path):
    for t in range(4):
        path = tmp_path / f"data/F/c11/{t}.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"{t}\n")
    (tmp_path / "data/X.csv").write_text("0\n")
    (tmp_path / "data/FGlob.csv").write_text("10\n20\n30\n40\n")
    run.link_steps(tmp_path / "data", tmp_path / "half", 2)
    found = sorted((tmp_path / "half/F/c11").iterdir())
    assert [p.read_text() for p in found] == ["1\n", "3\n"]
    assert (tmp_path / "half/FGlob.csv").read_text() == "20\n40\n"
    assert (tmp_path / "half/X.csv").read_text() == "0\n"


def test_a_cropped_copy_loses_rows_but_no_force(tmp_path):
    (tmp_path / "data/Ux").mkdir(parents=True)
    for name in ("X.csv", "Ux/0.csv", "FGlob.csv"):
        (tmp_path / "data" / name).write_text("1\n2\n3\n4\n")
    run.crop(tmp_path / "data", tmp_path / "less", 1)
    assert (tmp_path / "less/Ux/0.csv").read_text() == "2\n3\n"
    assert (tmp_path / "less/FGlob.csv").read_text() == "1\n2\n3\n4\n"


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


def test_strain_from_the_model_file_in_fixed_axes(tmp_path):
    # One square, stretched along y by 10% and then turned by 90 degrees.
    nodes = np.array([[-1.0, -1], [1, -1], [1, 1], [-1, 1]])
    moved = nodes @ np.array([[1.0, 0], [0, 1.1]]) @ np.array([[0.0, 1], [-1, 0]])
    np.savez(
        tmp_path / "model.npz",
        nodes=nodes, elements=[[0, 1, 2, 3]], bottom=[0, 1], top=[2, 3], fixed=0,
        displacements=[0 * nodes, moved - nodes], force=[0.0, 5.0], sheet="{}",
    )  # fmt: skip
    model = Model(tmp_path / "model.npz", every=2)
    x, y = np.array([[0.2, np.nan]]), np.array([[-0.3, np.nan]])
    found = log_strain(model.gradient(x, y))
    assert model.force.tolist() == [5.0] and np.isnan(found[0, :, 0, 1]).all()
    assert np.allclose(found[0, :, 0, 0], [np.log(1.1), 0, 0])


def test_outline_and_section_force_of_a_homogeneous_state():
    y = np.array([-15.0, 0.0, 15.0])
    left, right = outline(S["specimen"]["cuts"], WIDTH, y)
    assert np.allclose(left, [-22.5, -11.5, -22.5]) and np.allclose(right, -left)
    with pytest.raises(SystemExit):
        outline(["0,0,2"], WIDTH, y)

    x, y = np.meshgrid((np.arange(90) - 44.5) * 0.5, (np.arange(50) - 24.5) * 0.5)
    left, right = outline(S["specimen"]["cuts"], WIDTH, y[:, 0])
    outside = (x < left[:, None]) | (x > right[:, None])
    f, stress = np.zeros((4, *x.shape)), np.zeros((3, *x.shape))
    f[0], f[3], stress[1] = 0.98, 1.05, 200.0
    f[:, outside] = np.nan
    _, forces = section_forces(S, x, y, f, stress)
    volume = np.exp((1 - 2 * NU) / E * 200)
    assert np.allclose(forces, volume * 200 / 1.05 * (right - left) * 1.5)


def test_scatter_without_motion():
    x, y = (v.ravel() for v in np.mgrid[0:9:40j, 0:7:30j])
    noise = np.random.default_rng(1).normal(size=(4, 3, x.size))
    moved = noise + 5 + 2 * x - y
    assert np.allclose(without_motion(moved, x, y), 1, atol=0.03)


def test_error_of_a_flow_curve_as_in_the_readme_of_the_dataset():
    # The published parameters and errors of the noisy data.
    for params, error in (
        ([173.711, 500.541, 0.51101], 0.50),
        ([174.019, 502.464, 0.51198], 0.34),
    ):
        assert round(curve_error(params, TRUTH, (1e-3, 0.18)), 2) == error
    assert [rounded_down(v) for v in (0.1818, 0.0999, 0.18)] == [0.18, 0.099, 0.18]


def test_numbers_in_the_template():
    numbers = {"a": {"b": [1.23456, 2]}, "n": 7}
    assert fill("{{a.b.0:.2f}} {{n}} {{a.b.1}}", numbers) == "1.23 7 2"
    with pytest.raises(KeyError):
        fill("{{missing}}", numbers)


# Numbers which may stand in the text itself: they are no results and no settings.
WRITTEN = (
    r"\[\d+ [^\]]*\]\([^)]*\)",  # links to sections, with their number
    r"\]\([^)]*\)",  # addresses and targets of links
    r"^#+ .*$",  # numbers of sections
    r"^\d+\. ",  # numbered lists
    r"(?<!load )\b[Ss]tep \d+",  # references to sections
    r"\bY0\b|Yld2000-2D|\b[Ss]train 22\b",  # names
    r"\b22 is along the pull, 11 is across it, and 12 is the shear",
    r"black at 0 to white at 255",  # the scale of the grey levels
)


def test_every_number_of_the_document_comes_from_the_run():
    text = (run.HERE / "template.md").read_text()
    text = re.sub(r"(?s)```.*?```|`[^`\n]*`|\{\{.*?\}\}|<!--.*?-->", " ", text)
    for pattern in WRITTEN:
        text = re.sub(pattern, " ", text, flags=re.M)
    left = [line for line in text.splitlines() if re.search(r"\d", line)]
    assert not left, "write these numbers as {{...}}:\n" + "\n".join(left)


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
    command = [run.BINARY, tmp_path / "strip", "--from", "F", "--repeats", "1"]
    command += ["--hardening", "ludwik"]
    command += ["--youngs-modulus", str(E), "--poisson-ratio", str(NU)]
    subprocess.run([*command, "--write", tmp_path / "fit"], check=True, stdout=-3)
    fit = read_fit(tmp_path / "fit")
    assert fit.failed == 0 and largest(fit.params, TRUTH, (1e-3, 0.18)) < 1e-3
