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


def _signed_volume(coords, centre, a, b, c):
    u, v, w = ([p - q for p, q in zip(coords[x], coords[centre])] for x in (a, b, c))
    return (
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
    )


def test_generate_3d_is_etkdg_and_keeps_the_configuration():
    volumes = []
    for smiles in ("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O"):
        mol = chematic.from_smiles(smiles)
        coords = mol.generate_3d()
        assert coords == mol.generate_3d_etkdg()
        assert len(mol.generate_3d_dreiding()) == mol.atom_count
        volumes.append(_signed_volume(coords, 1, 0, 2, 3))
    # Seen from N, `@@` is H, CH3, COOH clockwise.
    assert volumes[0] * volumes[1] < 0
    assert min(map(abs, volumes)) > 1.0
