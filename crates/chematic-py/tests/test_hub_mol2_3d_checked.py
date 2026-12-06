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


@pytest.mark.parametrize(('smiles', 'planar'), [
    ('CC(F)Cl', True), ('C[C@H](O)F', False),
    ('C/C=C/C', True), ('C/C=C\\C', True), ('C[S@](=O)CC', False),
])
def test_adaptive_checked_mol2_read_by_rdkit(smiles, planar):
    text, actual_planar = chematic.smiles_to_mol2_rdkit_checked(smiles)
    assert actual_planar is planar
    mol = Chem.MolFromMol2Block(text)
    assert mol is not None
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def test_adaptive_checked_mol2_rejects_isotope_and_invalid_seed():
    for smiles in ('[13CH4]', 'CC.CC', 'C[C@H](F)Cl |&1:1|',
                   'NC(N)=NCCCC(N)P(=O)(O)O'):
        with pytest.raises(ValueError):
            chematic.smiles_to_mol2_rdkit_checked(smiles)
    with pytest.raises(ValueError):
        chematic.smiles_to_mol2_rdkit_checked('CC', max_seeds=0)
