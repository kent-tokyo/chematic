import json

import pytest

import chematic


def mols(*smiles):
    return [chematic.from_smiles(s) for s in smiles]


def test_hydroxyl_rewrite_loses_phenol_and_acid():
    report = chematic.compare_smarts_rewrite(
        "[OX2H]", "[OX2H][CX4]", mols("CCO", "Oc1ccccc1", "CC(=O)O", "CC(C)=O")
    )
    assert (report.molecules, report.both, report.neither) == (4, 1, 1)
    assert report.gained == []
    assert report.lost == [1, 2]
    assert not report.same
    example = report.lost_examples[0]
    assert (example["index"], example["heavy_atoms"]) == (2, 4)
    assert example["old"].matched
    assert example["new"].status == "explained"
    assert "No longer matched: 2" in report.summary
    assert json.loads(report.to_json()) == report.to_dict()
    assert "lost=2" in repr(report)


def test_gains_examples_chirality_and_errors():
    report = chematic.compare_smarts_rewrite(
        "[OX2H][CX4]", "[OX2H]", mols("Oc1ccccc1", "CCO", "CC(=O)O"), examples=2
    )
    assert report.gained == [0, 2]
    assert [e["index"] for e in report.gained_examples] == [2, 0]
    same = chematic.compare_smarts_rewrite("[OH]", "[OX2H1]", mols("CCO", "CC"))
    assert same.same and "Same result on all 2 molecules" in str(same)
    chiral = chematic.compare_smarts_rewrite(
        "C[CH](N)O", "C[C@H](N)O", mols("C[C@H](N)O", "C[C@@H](N)O"), use_chirality=True
    )
    assert len(chiral.lost) == 1
    with pytest.raises(ValueError):
        chematic.compare_smarts_rewrite("C(", "C", [])
