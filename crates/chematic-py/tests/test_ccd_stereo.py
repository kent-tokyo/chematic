from pathlib import Path

import pytest

import chematic

FIXTURE = Path(__file__).parents[3] / "scripts/validation/isomer_truth/tests/fixtures/mini_components.cif"


def alanine():
    return FIXTURE.read_text(encoding="utf-8").split("\ndata_")[0]


def test_strict_consensus_and_conflict():
    report = chematic.from_ccd_stereo(alanine())
    assert [(c["atom_ids"], c["assigned"], c["status"]) for c in report["checks"]] == [
        (["C2"], "S", "agree")
    ]
    wrong = alanine().replace("TA1 C2 C 0 S", "TA1 C2 C 0 R")
    with pytest.raises(ValueError):
        chematic.from_ccd_stereo(wrong)
    checked = chematic.from_ccd_stereo(wrong, mode="coordinates_checked")
    assert checked["checks"][0]["status"] == "conflict"
    assert checked["mol"].smiles == report["mol"].smiles


def test_unknown_mode():
    with pytest.raises(ValueError):
        chematic.from_ccd_stereo(alanine(), mode="guess")
