"""uv run --project scripts/dic --with pytest pytest scripts/dic"""

import json

import cv2
import numpy as np
import pytest

import make_images
from camera import Recording, record
from images import Mesh, from_calculix, read_working_folder, write_fe_model


@pytest.fixture
def working_folder(tmp_path):
    """As CalculiX leaves it: one element, 4 x 6 mm, stretched by 2% and 4%."""
    folder = tmp_path / "work"
    folder.mkdir()
    nodes = np.array([[-2, -3], [2, -3], [2, 3], [-2, 3]], float)
    np.savez(
        folder / "mesh.npz",
        nodes=nodes,
        elements=np.array([[0, 1, 2, 3]]),
        bottom=np.array([0, 1]),
        top=np.array([2, 3]),
        fixed=0,
    )
    model = {"sheet": {"width": 4.0}, "thickness": 1.2, "pull": [0.1, 0.2]}
    (folder / "model.json").write_text(json.dumps(model))
    # A hundredth of the sheet, so forces are scaled by 100.
    (folder / "job.inp").write_text("*SOLID SECTION, ELSET=EALL\n0.012\n")
    tables = []
    for t, stretch in enumerate((0.02, 0.04), start=1):
        rows = "".join(
            f"{i} {0.0:.6E} {stretch * (y + 3):.6E} 0.0\n"
            for i, (_, y) in enumerate(nodes, start=1)
        )
        tables.append(f" displacements for set NALL and time  {t}.\n\n{rows}\n")
        tables.append(f" total force for set TOP and time  {t}.\n\n0. {t}.5 0.\n\n")
    (folder / "job.dat").write_text("".join(tables))
    return folder


def test_fe_model_file_gives_the_model_of_the_folder(working_folder, tmp_path):
    path = tmp_path / "model.npz"
    write_fe_model(path, read_working_folder(working_folder))
    (from_folder, force), (from_file, again) = (
        from_calculix(source, 4.0, 0.05) for source in (working_folder, path)
    )
    assert force.tolist() == again.tolist() == [150.0, 250.0]
    for name in ("displacements", "shape", "mm_per_pixel", "origin", "thickness"):
        assert np.array_equal(getattr(from_folder, name), getattr(from_file, name))
    for name, value in vars(from_folder.mesh).items():
        assert np.array_equal(value, getattr(from_file.mesh, name)), name
    assert isinstance(from_file.mesh, Mesh) and from_file.thickness == 1.2


def test_recording(tmp_path):
    """Every image has its own stream, and the PNG images are those which DIC gets."""
    grey = np.linspace(20, 200, 30 * 40).reshape(30, 40)
    for name in ("cam0_00", "cam1_00", "cam0_01", "cam1_01", "target0_00"):
        stored = np.rint(256 * grey).astype(np.uint16)
        cv2.imwrite(str(tmp_path / f"{name}.tiff"), stored)
    noise = 0.4, 0.04, 7
    recording = Recording(tmp_path, noise, 0.02)

    def expected(camera, kind, number):
        random = np.random.default_rng([7, camera, kind, number])
        return record(np.rint(256 * grey) / 256, noise[:2], random, 0.02)

    # The streams of the published data: 0 specimen, 1 target, 2 unloaded.
    assert np.array_equal(recording.specimen(1, 1), expected(1, 0, 1))
    assert np.array_equal(recording.target(0, 0), expected(0, 1, 0))
    assert np.array_equal(recording.unloaded(0, 1), expected(0, 2, 1))
    other = Recording(tmp_path, (0.4, 0.04, 8), 0.02).specimen(1, 1)
    assert not np.array_equal(other, expected(1, 0, 1))
    recording.write(tmp_path / "png", unloaded=2)
    assert len(list((tmp_path / "png").iterdir())) == 9
    written = cv2.imread(str(tmp_path / "png/unloaded0_01.png"), cv2.IMREAD_UNCHANGED)
    assert written.dtype == np.uint8
    assert np.array_equal(written, expected(0, 2, 1))


SETTINGS = """
[images]
roi = 4.0
margin = 8
poses = 1
tilt = [0.1, 0.2]
threads = 2
[look]
preset = "realistic"
blur = 0.6
[noise]
a = 0.4
b = 0.04
seed = 1
[tests.one]
model = "model.npz"
[tests.two]
model = "model.npz"
roi = 3.0
"""


def test_settings(tmp_path):
    path = tmp_path / "settings.toml"
    path.write_text(SETTINGS)
    settings = make_images.read_settings(path)
    one, two = settings["tests"]["one"], settings["tests"]["two"]
    assert (one["roi"], two["roi"], two["margin"]) == (4.0, 3.0, 8)
    assert one["model"] == tmp_path / "model.npz"
    options = " ".join(make_images.image_options(one, settings["look"]))
    assert "--tilt 0.1 0.2" in options and "--realistic --blur 0.6" in options
    for old, new in (
        ("poses = 1", "pose = 1"),
        ('preset = "realistic"', 'preset = "real"'),
        ("b = 0.04", ""),
        ("roi = 3.0", "rio = 3.0"),
        ("[noise]", "[nois]"),
    ):
        path.write_text(SETTINGS.replace(old, new))
        with pytest.raises(SystemExit):
            make_images.read_settings(path)


def test_noise_seeds(tmp_path):
    path = tmp_path / "settings.toml"
    own = 'roi = 3.0\nnoise_seed = 201\npattern_seed = 5\n[tests.three]\nmodel = "m.npz"'
    path.write_text(SETTINGS.replace("roi = 3.0", own))
    settings = make_images.read_settings(path)
    two = settings["tests"]["two"]
    assert "--seed 5" in " ".join(make_images.image_options(two, settings["look"]))
    assert "noise_seed" not in two
    seeds = make_images.noise_seeds
    names = ["one", "two", "three"]
    assert seeds(settings, names, None) == {"one": 1, "two": 201, "three": 1}
    assert seeds(settings, names, 4) == {"one": 4, "two": 204, "three": 4}
    # Alone as with the others.
    assert seeds(settings, ["two"], 4) == {"two": 204}


def test_images_from_a_model_file(working_folder, tmp_path):
    write_fe_model(tmp_path / "model.npz", read_working_folder(working_folder))
    (tmp_path / "settings.toml").write_text(SETTINGS)
    command = [str(tmp_path / "settings.toml"), "--output", str(tmp_path / "out")]
    command += ["--tests", "one", "--steps", "1"]
    make_images.main(command)
    images = sorted(p.name for p in (tmp_path / "out/one/images").iterdir())
    assert images == [
        f"{name}_{n}.png"
        for name, count in (("cam0", 2), ("cam1", 2), ("target0", 1), ("target1", 1))
        for n in ("00", "01")[:count]
    ]
    assert not (tmp_path / "out/two").exists()
    # Nothing is written over.
    with pytest.raises(SystemExit, match="not empty"):
        make_images.main(command)
