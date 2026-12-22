"""`generate_3d_etkdg` and `bulk.generate_3d` return embedded conformers."""

import math

import pytest

import chematic

SMILES = ["CC(=O)Oc1ccccc1C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"]


@pytest.mark.parametrize("smiles", SMILES)
def test_bond_lengths_are_covalent_and_atoms_do_not_clash(smiles):
    mol = chematic.from_smiles(smiles)
    coords = mol.generate_3d_etkdg()
    assert len(coords) == mol.atom_count
    for a, b, *_ in mol.bond_table:
        assert 1.1 < math.dist(coords[a], coords[b]) < 1.65
    for i in range(len(coords)):
        for j in range(i):
            assert math.dist(coords[i], coords[j]) > 1.1
    assert chematic.bulk.generate_3d([smiles])[0] == coords
