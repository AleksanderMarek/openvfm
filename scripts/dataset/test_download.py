"""uvx pytest scripts/dataset/test_download.py"""

import sys

import download
import pack
import pytest


@pytest.fixture
def zips(tmp_path, monkeypatch):
    """A tiny dataset, packed, with its checksums in `download.PARTS`."""
    source = tmp_path / "made"
    for part in download.PARTS:
        (source / part / "F").mkdir(parents=True)
        (source / part / "F/0.csv").write_text(f"1.0,{part}\n")
    (source / "README.md").write_text("text\n")
    (source / "settings.toml").write_text("a = 1\n")
    monkeypatch.setattr(
        sys, "argv", ["", str(source), "--output", str(tmp_path / "zips")]
    )
    pack.main()
    for part in download.PARTS:
        monkeypatch.setitem(
            download.PARTS, part, download.sha256(tmp_path / f"zips/{part}.zip")
        )
    return tmp_path / "zips"


def run(zips, *more):
    download.main(["--source", str(zips), "--data", str(zips.parent / "data"), *more])


def test_download_twice_and_another_part_later(zips, capsys):
    run(zips)
    run(zips)
    assert "yld2000: all files are correct" in capsys.readouterr().out
    data = zips.parent / "data" / download.FOLDER
    assert not (data / "fe_models").exists()
    run(zips, "--parts", "fe_models")
    run(zips, "--check")
    assert (data / "fe_models/F/0.csv").read_text() == "1.0,fe_models\n"


def test_damaged_zip_leaves_nothing(zips):
    file = zips / "von_mises.zip"
    content = bytearray(file.read_bytes())
    content[len(content) // 2] ^= 1
    file.write_bytes(content)
    with pytest.raises(SystemExit, match="damaged"):
        run(zips)
    assert list((zips.parent / "data").iterdir()) == []


@pytest.mark.parametrize("fault", ["changed", "missing", "not in the dataset"])
def test_check_finds_faults_and_keeps_the_files(zips, fault):
    run(zips)
    file = zips.parent / "data" / download.FOLDER / "yld2000/F/0.csv"
    if fault == "changed":
        file.write_text("2.0\n")
    elif fault == "missing":
        file.unlink()
    else:
        (file.parent / "1.csv").write_text("3.0\n")
    for more in (["--check"], []):
        with pytest.raises(SystemExit, match=f"{fault}: yld2000/F"):
            run(zips, *more)
    assert fault != "changed" or file.read_text() == "2.0\n"
