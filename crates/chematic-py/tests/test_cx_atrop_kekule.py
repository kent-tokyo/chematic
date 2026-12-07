"""CX wedge perception through the Python binding (RDKit 2026.09.3 references)."""

import chematic


def test_cx_wedges_reconsidered_after_kekulization():
    mol, _ = chematic.from_cxsmiles(
        "O=C(O)c1ccc(-c2nc(-c3ccc4c(c3)OCO4)c(-c3ccccn3)[nH]2)cc1 "
        "|wU:9.20,19.28,6.30|"
    )
    assert sorted(mol.rdkit_atropisomers()) == [
        (6, 7, "CW"), (9, 10, "CW"), (19, 20, "CW")
    ]
    assert {(tuple(item["bond_atoms"]), item["descriptor"]) for item in mol.cip_stereo()} == {
        ((9, 10), "M"), ((19, 20), "P")
    }


def test_cx_wedged_kekule_double_is_aromatized_before_recheck():
    mol, _ = chematic.from_cxsmiles(
        "OC(=O)C1=C(C=CC=C1)C2=C3C=CC(=O)C(=C3OC4=C2C=CC(=C4Br)O)Br "
        "|wD:9.10,10.17,1.0|"
    )
    assert sorted(mol.rdkit_atropisomers()) == [(1, 3, "CW"), (4, 9, "CCW")]
    assert {(tuple(item["bond_atoms"]), item["descriptor"]) for item in mol.cip_stereo()} == {
        ((1, 3), "M"), ((4, 9), "M")
    }
