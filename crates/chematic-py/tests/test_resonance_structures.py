import pytest

import chematic


def test_carboxylate():
    report = chematic.from_smiles("CC(=O)[O-]").resonance_structures()
    assert report["status"] == "complete"
    assert report["conjugated_systems"] == 1
    assert len(report["structures"]) == 2
    assert report["changes_stereo_bond"] == [False, False]


def test_kekule_forms_and_limit():
    mol = chematic.from_smiles("c1ccc2ccccc2c1")
    assert len(mol.resonance_structures()["structures"]) == 1
    assert len(mol.resonance_structures(kekule_all=True)["structures"]) == 3
    limited = mol.resonance_structures(kekule_all=True, max_structures=2)
    assert limited["status"] == "structure_limit"
    assert len(limited["structures"]) == 2


def test_invalid_input():
    with pytest.raises(ValueError):
        chematic.from_smiles("CC").resonance_structures(max_structures=0)
