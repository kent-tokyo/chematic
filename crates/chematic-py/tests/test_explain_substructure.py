import json

import pytest

import chematic


def test_explains_aliphatic_query_on_aromatic_ring():
    report = chematic.from_smiles("c1ccccc1").explain_substructure("[C]")
    assert report.status == "explained"
    assert not report.matched
    cause = report.causes[0]
    assert cause["relaxed"][0]["kind"] == "aromaticity"
    assert cause["alternative_smarts"] == "[c]"
    assert "Matching alternative: [c]" in report.summary
    assert report.failed_atoms == [0]
    assert json.loads(report.to_json()) == report.to_dict()


def test_matched_and_limits():
    report = chematic.from_smiles("CCO").explain_substructure("[OH]")
    assert report.status == "matched"
    assert report.matches == [[2]]
    report = chematic.from_smiles("CCOC(C)=O").explain_substructure(
        "[CX3](=O)[OX2H1]", max_attempts=2
    )
    assert report.status == "limit_exceeded"
    assert report.limit == "attempts"


def test_chirality_and_svg():
    mol = chematic.from_smiles("F[C@](Cl)(Br)I")
    assert mol.explain_substructure("F[C@@](Cl)(Br)I", use_chirality=False).status == "matched"
    report = mol.explain_substructure("F[C@@](Cl)(Br)I")
    assert report.causes[0]["relaxed"][0]["kind"] == "stereo"
    svg = chematic.from_smiles("CC=O").explain_substructure_svg("CC-O")
    assert svg.lstrip().startswith("<")
    assert "<svg" in svg


def test_invalid_smarts_raises():
    with pytest.raises(ValueError):
        chematic.from_smiles("CCO").explain_substructure("[")
