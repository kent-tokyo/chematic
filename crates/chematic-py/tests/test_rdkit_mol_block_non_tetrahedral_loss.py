"""rdkit_mol_block_2d names the non-tetrahedral stereo a MOL block cannot hold."""

import warnings

import pytest

import chematic


@pytest.mark.parametrize(
    "smiles, atom",
    [
        ("[F][Pt@SP1]([Cl])([Br])[I]", 1),
        ("C[As@TB8](F)(Cl)(Br)I", 1),
        ("F[S@OH16](F)(F)(F)(F)Cl", 1),
    ],
)
def test_non_tetrahedral_centre_warns(smiles, atom):
    mol = chematic.from_smiles(smiles)
    with pytest.warns(chematic.StereoLossWarning, match=rf"non-tetrahedral centres .*atoms {atom}\)"):
        block = mol.rdkit_mol_block_2d()
    assert "M  END" in block
    with pytest.raises(ValueError, match="non-tetrahedral"):
        mol.rdkit_mol_block_2d(strict=True)


def test_tetrahedral_block_is_silent_and_unchanged():
    mol = chematic.from_smiles("C[C@H](O)F")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        block = mol.rdkit_mol_block_2d()
        assert mol.rdkit_mol_block_2d(strict=True) == block
