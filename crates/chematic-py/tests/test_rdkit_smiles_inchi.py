"""Opt-in sanitized SMILES model for standard InChI."""
import pytest
import chematic


def test_sanitized_model_and_key_are_consistent_and_opt_in():
    mol = chematic.from_smiles('[H]=C(O)C')
    original = mol.standard_inchi
    assert mol.standard_inchi_rdkit_smiles_model == 'InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3'
    assert mol.standard_inchikey_rdkit_smiles_model == 'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'
    assert mol.standard_inchi == original
    assert mol.standard_inchi_rdkit_smiles_model != original


def test_sanitized_model_rejects_invalid_hydrogen():
    mol = chematic.from_smiles('[2H]=C(O)C')
    with pytest.raises(RuntimeError):
        _ = mol.standard_inchi_rdkit_smiles_model
    with pytest.raises(RuntimeError):
        _ = mol.standard_inchikey_rdkit_smiles_model
