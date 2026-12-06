import pytest
import chematic

Chem = pytest.importorskip('rdkit.Chem')


@pytest.mark.parametrize('smiles', ['C[C@H](O)F', 'C[C@@H](O)F', 'C/C=C/C', 'C[n+]1ccccc1'])
def test_checked_3d_mol2_read_by_rdkit(smiles):
    text = chematic.smiles_to_mol2_3d_checked(smiles)
    result = Chem.MolFromMol2Block(text)
    assert result is not None
    assert Chem.MolToSmiles(result) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def test_checked_3d_refuses_isotope_and_disconnected():
    with pytest.raises(ValueError):
        chematic.smiles_to_mol2_3d_checked('[13CH4]')
    with pytest.raises(ValueError):
        chematic.smiles_to_mol2_3d_checked('CC.CC')
    with pytest.raises(ValueError, match='read-back identity differs'):
        chematic.smiles_to_mol2_3d_checked('C[C@H](O)C(F)Cl')
    with pytest.raises(ValueError, match='plain SMILES'):
        chematic.smiles_to_mol2_3d_checked('C[C@H](F)Cl |&1:1|')
