"""V2000 preserves representable wildcard non-node hydrogens."""
import chematic
import pytest


@pytest.mark.parametrize("smiles", ["[*H]C", "[13*H-]C", "C[*H2]", "[*H]=O", "[*H]#N", "[*H13]C"])
def test_v2000_wildcard_hydrogens(smiles):
    original = chematic.from_smiles(smiles)
    block = original.to_mol_block()
    assert chematic.from_mol_block(block).rdkit_smiles == original.rdkit_smiles
    rdkit = pytest.importorskip("rdkit.Chem")
    observed = rdkit.MolFromMolBlock(block)
    reference = rdkit.MolFromSmiles(smiles)
    assert observed is not None and reference is not None
    assert rdkit.MolToSmiles(observed) == rdkit.MolToSmiles(reference)
