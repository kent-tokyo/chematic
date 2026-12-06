"""Optional RDKit-style SMILES hydrogen treatment for standard InChI."""
import pytest
import chematic


def test_explicit_hydrogen_model_is_opt_in():
    mol = chematic.from_smiles('[H]=C(O)C')
    original = mol.standard_inchi
    assert mol.standard_inchi_rdkit_hydrogen_model == 'InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3'
    assert original != mol.standard_inchi_rdkit_hydrogen_model
    assert mol.standard_inchi == original
    assert mol.standard_inchikey_rdkit_hydrogen_model == 'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'
    assert mol.standard_inchikey != mol.standard_inchikey_rdkit_hydrogen_model


@pytest.mark.parametrize('smiles', ['CCO', '[H]C(O)C', '[2H]C(O)C', '[H][C@](F)(Cl)Br'])
def test_common_graphs_preserve_inchi(smiles):
    mol = chematic.from_smiles(smiles)
    assert mol.standard_inchi_rdkit_hydrogen_model == mol.standard_inchi
    assert mol.standard_inchikey_rdkit_hydrogen_model == mol.standard_inchikey


def test_invalid_isotopic_hydrogen_bond_is_rejected():
    mol = chematic.from_smiles('[2H]=C(O)C')
    with pytest.raises(RuntimeError):
        _ = mol.standard_inchi_rdkit_hydrogen_model
    with pytest.raises(RuntimeError):
        _ = mol.standard_inchikey_rdkit_hydrogen_model
