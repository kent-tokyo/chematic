"""Read hub MOL2 formal charges with an independent RDKit installation."""
import pytest

import chematic

Chem = pytest.importorskip("rdkit.Chem")


@pytest.mark.parametrize("smiles", [
    "[CH3-]", "[CH3+]", "C[CH2-]", "C[CH2+]", "[C-]#N", "[Fe+2]",
    "[O-]C=O", "[NH3+]CC(=O)[O-]", "[O-][N+](=O)c1ccccc1",
    "C[N+](C)(C)C", "[NH4+]", "[Cl-]", "[BH4-]", "[N-]=[N+]=N",
    "[C+]1=CC=CC=C1",
])
def test_hub_charge_round_trip(smiles):
    expected = Chem.MolFromSmiles(smiles)
    assert expected is not None
    text = chematic.convert(smiles, "smi", "mol2")
    actual = Chem.MolFromMol2Block(text)
    assert actual is not None
    assert Chem.MolToSmiles(actual) == Chem.MolToSmiles(expected)
