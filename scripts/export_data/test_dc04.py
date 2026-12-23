"""uv run --project scripts/export_data --with pytest pytest scripts/export_data"""

from pathlib import Path

import numpy as np
import pytest
from dc04 import TABLE_7, bulge_table, dogbone_table, export_test
from scipy.io import loadmat, savemat

F = np.array([[0.98, 0.01], [0.02, 1.05]])
TABLE = [2, 3, 5]
PREPARED = [2, 4]


def write_source(
    source: Path, angle: float = 60.0, thickness: float = 1.5, factor: float = 1.0
) -> None:
    """A 5 x 6 grid under a gradient growing with the step, and its trimmed inside."""
    x, y = np.meshgrid(0.2 * np.arange(6), 1.0 - 0.1 * np.arange(5))
    x[0, 0] = y[0, 0] = np.nan
    growth = np.arange(1, 7) / 6
    ux = np.stack([k * (F[0, 0] - 1) * x + k * F[0, 1] * y for k in growth], axis=-1)
    uy = np.stack([k * F[1, 0] * x + k * (F[1, 1] - 1) * y for k in growth], axis=-1)
    force = 1000.0 * growth[:, None]
    (source / "displacement").mkdir(parents=True)
    (source / "vfm").mkdir()
    raw = {"X": x, "Y": y, "Ux": ux, "Uy": uy, "FGlob": force}
    savemat(source / "displacement/DN_4_1_displacement_data_reprocessed.mat", raw)

    inside = (slice(0, 4), slice(0, 4))
    x, y = x[inside], y[inside]
    index = np.flatnonzero(~np.isnan(x.ravel(order="F")))
    rows = np.array(PREPARED) - 1
    gradient = np.eye(2) + growth[rows, None, None] * (F - np.eye(2))
    left, stretch, _ = np.linalg.svd(gradient)
    strain = (left * np.log(factor * stretch)[:, None, :]) @ np.swapaxes(left, -1, -2)

    def points(values: np.ndarray) -> np.ndarray:
        return np.tile(values, (len(index), 1))

    names = {"c11": (0, 0), "c12": (0, 1), "c21": (1, 0), "c22": (1, 1)}
    prepared = {
        "X": x,
        "Y": y,
        "area": np.full(x.shape, 0.2 * 0.1 * thickness),
        "FGlob": force[rows],
        "dataInfo": {"angle": angle, "frames": PREPARED},
        "testProp": {"indexlist": index[:, None] + 1},
        "deformation": {
            "F": {k: points(gradient[:, i, j]) for k, (i, j) in names.items()},
            "strain": {k: points(strain[:, i, j]) for k, (i, j) in names.items() if k != "c21"},
        },
    }
    savemat(source / "vfm/DN_4_1_deformation_data_VFM.mat", prepared)


def grid(file: Path) -> np.ndarray:
    return np.genfromtxt(file, delimiter=",")


def test_both_forms_of_a_test(tmp_path, monkeypatch):
    monkeypatch.setitem(TABLE_7, "DN-30-1", TABLE)
    write_source(tmp_path / "in")
    export_test(tmp_path / "in", tmp_path / "out", "DN-30-1")

    folder = tmp_path / "out/DN-30-1"
    f12 = grid(folder / "F/c12/1.csv")
    assert f12.shape == (4, 4) and np.isnan(f12[0, 0])
    assert np.allclose(f12[1:], F[0, 1] * 4 / 6)
    assert grid(folder / "FGlob.csv") == pytest.approx([1000 * 2 / 6, 1000 * 4 / 6])
    assert len(list((folder / "strain/c22").iterdir())) == 2

    folder = tmp_path / "out/DN-30-1_displacement"
    listed = np.genfromtxt(folder / "steps.csv", delimiter=",", skip_header=1)
    assert listed.tolist() == [[2, 1, 1], [3, 0, 1], [4, 1, 0], [5, 0, 1]]
    x, y = grid(folder / "X.csv"), grid(folder / "Y.csv")
    expected = 5 / 6 * (F[1, 0] * x + (F[1, 1] - 1) * y)
    assert np.allclose(grid(folder / "Uy/3.csv"), expected, atol=1e-15, equal_nan=True)
    assert grid(folder / "FGlob.csv")[3] == pytest.approx(1000 * 5 / 6)


@pytest.mark.parametrize("wrong", [{"angle": 30.0}, {"thickness": 1.4}, {"factor": 1.001}])
def test_unexpected_angle_thickness_or_strain_stops(tmp_path, monkeypatch, wrong):
    monkeypatch.setitem(TABLE_7, "DN-30-1", TABLE)
    write_source(tmp_path / "in", **wrong)
    with pytest.raises(SystemExit):
        export_test(tmp_path / "in", tmp_path / "out", "DN-30-1")


def test_reference_tables(tmp_path):
    """The transverse strain in the file has the elastic part with the wrong sign."""
    stress = np.array([200.0, 300.0])
    axial, r = np.array([0.01, 0.1]), 1.8
    transverse = -r / (1 + r) * axial
    file = {
        "stress": stress[:, None],
        "strain_p": {"c22": axial[:, None], "c11": (transverse - 0.6 * stress / 200e3)[:, None]},
    }
    savemat(tmp_path / "a.mat", {"dogbone": file})
    table = dogbone_table(loadmat(tmp_path / "a.mat")["dogbone"][0, 0])
    assert np.allclose(table, np.column_stack([axial, transverse, stress]))
    bulge = {"exx": [[0.1]], "eyy": [[0.08]], "stress_membrane": [[400.0]]}
    savemat(tmp_path / "b.mat", {"bulge": bulge})
    assert bulge_table(loadmat(tmp_path / "b.mat")["bulge"][0, 0]).tolist() == [[0.1, 0.08, 400]]
