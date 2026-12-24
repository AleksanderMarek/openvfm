"""Without CalculiX: what `specimen.py` refuses before it starts."""

import json
import sys

import pytest
import specimen


def refusal(monkeypatch, capsys, *arguments) -> str:
    monkeypatch.setattr(sys, "argv", ["specimen.py", *map(str, arguments)])
    monkeypatch.setattr(specimen, "solve", lambda *_, **__: pytest.fail("it ran"))
    with pytest.raises(SystemExit):
        specimen.main()
    return capsys.readouterr().err


def test_exact_values_of_fully_integrated_elements_are_refused(
    tmp_path, monkeypatch, capsys
):
    folders = "--output", tmp_path / "out", "--exact", tmp_path / "exact"
    said = refusal(monkeypatch, capsys, *folders, "--element", "CPS8")
    assert "use CPS8R" in said
    # Also for results which are kept from a run without --exact.
    (tmp_path / "model.json").write_text(json.dumps({"element": "CPS8"}))
    said = refusal(monkeypatch, capsys, *folders, "--work", tmp_path, "--reuse")
    assert "use CPS8R" in said
    assert not (tmp_path / "out").exists()
