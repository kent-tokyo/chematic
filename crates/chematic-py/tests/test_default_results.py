"""The defaults give the pinned results; a change needs a recorded reason."""

import importlib.util
import json
from pathlib import Path

import pytest

_SCRIPT = Path(__file__).resolve().parents[3] / "scripts" / "generators" / "default_results.py"


@pytest.fixture(scope="module")
def pins():
    if not _SCRIPT.is_file():
        pytest.skip("needs the repository's scripts directory")
    spec = importlib.util.spec_from_file_location("default_results", _SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_default_results_are_unchanged(pins):
    assert pins.main(["--check"]) == 0


def test_a_hand_edit_or_a_change_fails(pins, tmp_path, monkeypatch, capsys):
    data = json.loads(pins.PINNED.read_text(encoding="utf-8"))
    edited = tmp_path / "pinned.json"
    monkeypatch.setattr(pins, "PINNED", edited)
    first = next(iter(data["results"]))
    hashes = data["results"][first].split()
    hashes[data["fields"].index("mw")] = "0" * 8
    data["results"][first] = " ".join(hashes)
    edited.write_text(json.dumps(data), encoding="utf-8")
    assert pins.main(["--check"]) == 1
    assert "mw" in capsys.readouterr().out
    # Values brought up to date by hand, without a recorded reason.
    data["results"] = pins.current()
    data["changes"][-1]["digest"] = "0" * 64
    edited.write_text(json.dumps(data), encoding="utf-8")
    assert pins.main(["--check"]) == 1
    assert pins.main(["--reason", "test"]) == 0
    assert pins.main(["--check"]) == 0
