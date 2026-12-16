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


def test_stereo_determination_of_unspecified_lactic_acid():
    report = chematic.from_smiles("CC(O)C(=O)O").stereo_determination("C[C@H](O)C(=O)O")
    assert report.determination == "some_match"
    assert (report.isomers, report.matching, report.unassigned) == (2, 1, 1)
    assert report.deciding_atoms == [1]
    assert report.non_matching_explanation.status == "explained"
    assert report.matching_example != report.non_matching_example
    assert json.loads(report.to_json()) == report.to_dict()
    assert "some_match" in repr(report)
    fixed = chematic.from_smiles("C[C@H](O)C(=O)O").stereo_determination("C[C@H](O)C(=O)O")
    assert fixed.determination == "all_match" and fixed.non_matching_explanation is None
    limited = chematic.from_smiles("CC(O)C(Cl)C(O)C").stereo_determination(
        "C[C@H](O)CC", max_isomers=2
    )
    assert limited.determination == "undetermined" and "limit" in limited.reason
    with pytest.raises(ValueError):
        chematic.from_smiles("CC").stereo_determination("C[C@H")
