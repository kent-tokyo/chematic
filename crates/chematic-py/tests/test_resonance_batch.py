import chematic
import pytest


def test_batch_matches_one_at_a_time():
    mols = [chematic.from_smiles(s) for s in ("CC(=O)[O-]", "c1ccccc1", "CCO")] * 30
    reports = chematic.resonance_structures_batch(mols, kekule_all=True)
    assert len(reports) == len(mols)
    for mol, report in zip(mols, reports):
        single = mol.resonance_structures(kekule_all=True)
        assert report["status"] == single["status"]
        assert [m.smiles for m in report["structures"]] == [m.smiles for m in single["structures"]]


def test_batch_names_the_failing_molecule():
    with pytest.raises(ValueError, match="molecule 0"):
        chematic.resonance_structures_batch([chematic.from_smiles("CCO")], max_structures=0)


@pytest.mark.parametrize("index", [63, 64, 65])
def test_batch_numbers_molecules_across_blocks(index):
    # Acetate has parameters everywhere; strict mode refuses the molecule with Fe.
    mols = [chematic.from_smiles("CC(=O)[O-]")] * 130
    mols[index] = chematic.from_smiles("[Fe]")
    with pytest.raises(ValueError, match=f"molecule {index}:"):
        chematic.gasteiger_reports(mols, strict=True)
