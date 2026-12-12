"""Wildcard identities exposed through atom_table and the compatibility API."""
import pytest

import chematic
from chematic import rdkit_compat


@pytest.mark.parametrize(
    "smiles, expected",
    [
        ("*C", [("*", 0, 0, 0, 1), ("C", 6, 0, 3, 1)]),
        ("[13*H-]C", [("*", 0, -1, 1, 1), ("C", 6, 0, 3, 1)]),
        ("C[*]N", [("C", 6, 0, 3, 1), ("*", 0, 0, 0, 2), ("N", 7, 0, 2, 1)]),
        ("[H]C", [("H", 1, 0, 0, 1), ("C", 6, 0, 3, 1)]),
    ],
)
def test_wildcard_and_real_atom_fields(smiles, expected):
    source = chematic.from_smiles(smiles)
    assert [(a[0], a[1], a[2], a[4], a[5]) for a in source.atom_table] == expected
    atoms = rdkit_compat.Mol(source).GetAtoms()
    assert [(a.GetSymbol(), a.GetAtomicNum(), a.GetFormalCharge(), a.GetTotalNumHs(), a.GetDegree())
            for a in atoms] == expected
