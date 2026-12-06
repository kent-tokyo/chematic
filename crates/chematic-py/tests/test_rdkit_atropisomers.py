"""Atropisomers read from wedges, against RDKit 2026.09.3."""

from pathlib import Path

import chematic

FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "fixtures" / "rdkit_atropisomer"
BIARYL = "Cc1cccc(Cl)c1-c1c(C)cccc1Br"


def test_molblock_wedges_give_rdkit_tags():
    for name, tag in [("biaryl_cw_2d.mol", "CW"), ("biaryl_ccw_3d.mol", "CCW")]:
        mol = chematic.from_mol_block((FIXTURES / name).read_text(encoding="utf-8"))
        assert mol.rdkit_atropisomers() == [(7, 8, tag)]


def test_cxsmiles_wedges_give_rdkit_tags():
    mol, _ = chematic.from_cxsmiles(BIARYL + " |wU:7.6|")
    assert mol.rdkit_atropisomers() == [(7, 8, "CW")]
    mol, _ = chematic.from_cxsmiles(BIARYL + " |wD:7.6|")
    assert mol.rdkit_atropisomers() == [(7, 8, "CCW")]
    assert chematic.from_smiles(BIARYL).rdkit_atropisomers() == []


def test_cip_stereo_labels_the_axis_p_or_m():
    for field, label in [("wU:7.6", "P"), ("wD:7.6", "M")]:
        mol, _ = chematic.from_cxsmiles(f"{BIARYL} |{field}|")
        assert mol.cip_stereo() == [
            {"atom_idx": 7, "bond_idx": 8, "bond_atoms": (7, 8), "descriptor": label}
        ]
