"""A near-stationary structure must retain its actual force-field energy."""
import pytest
import chematic

# Formic acid, refined from the fixed RDKit.js corpus (hydrogenated atom order).
COORDS = [
    [0.8114645723961205, -0.5565199639517356, -0.032899019737270656],
    [-0.4213011561770332, -0.028262610369312137, 0.00511147989301422],
    [-0.6034689799517199, 1.1735975377935703, 0.05313380526027172],
    [1.4084582364914275, 0.22065666301556594, -0.012327306322399144],
    [-1.1951526727587973, -0.8094716264880775, -0.013018959093618493],
]


def test_mmff_no_trial_reports_existing_energy():
    mol = chematic.from_smiles('OC=O').add_hydrogens()
    before = mol.rdkit_mmff_energy(COORDS)
    status, energy, coords = mol.rdkit_mmff_optimize(COORDS)
    assert status == 0
    assert coords == COORDS
    assert before == pytest.approx(-25.5748658061, abs=1e-7)
    assert energy == pytest.approx(before, abs=1e-10)
    field = mol.mmff_force_field(COORDS)
    assert field.minimize_() == pytest.approx((0, before), abs=1e-10)
    result = mol.mmff_force_field(COORDS).minimize_with_timeout_(10)
    assert result['force_field_status'] == 0
    assert result['energy'] == pytest.approx(before, abs=1e-10)


def test_uff_no_trial_reports_existing_energy():
    coords = [
        [0.814320648140251, -0.5554076310373047, -0.032317926655450795],
        [-0.4707269501565285, -0.026386263310288066, 0.006661854575494017],
        [-0.6440685303268094, 1.2196797258987733, 0.05255879558910208],
        [1.625906855682118, 0.050893920778813266, -0.024402550641094728],
        [-1.325432023339008, -0.6887797523299963, -0.002500172868052944],
    ]
    mol = chematic.from_smiles('OC=O').add_hydrogens()
    before = mol.rdkit_uff_energy(coords)
    status, energy, returned = mol.rdkit_uff_optimize(coords)
    assert status == 0
    assert returned == coords
    assert before == pytest.approx(0.3122115681, abs=1e-7)
    assert energy == pytest.approx(before, abs=1e-10)
    field = mol.uff_force_field(coords)
    assert field.minimize_() == pytest.approx((0, before), abs=1e-10)
    result = mol.uff_force_field(coords).minimize_with_timeout_(10)
    assert result['force_field_status'] == 0
    assert result['energy'] == pytest.approx(before, abs=1e-10)
