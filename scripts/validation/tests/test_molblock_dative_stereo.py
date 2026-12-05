"""RDKit readback of unspecified double bonds next to dative edges."""
import pytest

chematic = pytest.importorskip("chematic")
Chem = pytest.importorskip("rdkit.Chem")


@pytest.mark.parametrize("smiles", [
    "C=COC(=O)n1c([S+]([O-])CC2=NC=CC(SCC)=C->2C)nc2ccccc21",
    "CN(CCO)CC[CH]([Pt])CCCOC1=Cc2c(C=C<-1)oc(-c1ccccc1)cc2=O",
    "NCCn1n[c]2(->[Pt])c3c(c(NCCNCCO)ccc31)SC1<-C2=CC=CC=1",
])
def test_unspecified_stereo_remains_unspecified_after_readback(smiles):
    input_mol = Chem.MolFromSmiles(smiles)
    assert input_mol is not None
    block = chematic.from_smiles(smiles).rdkit_mol_block_2d()
    output_mol = Chem.MolFromMolBlock(block)
    assert output_mol is not None
    assert Chem.MolToSmiles(output_mol) == Chem.MolToSmiles(input_mol)
