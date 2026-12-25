"""Which identifiers are the same for different spellings of one molecule."""

import pytest

import chematic

SPELLINGS = [
    ["c1ccccc1", "C1=CC=CC=C1"],
    ["Cc1ccccc1O", "CC1=CC=CC=C1O", "Oc1ccccc1C", "OC1=C(C)C=CC=C1"],
    ["c1ccncc1", "C1=CC=NC=C1", "n1ccccc1"],
    ["CC(=O)Oc1ccccc1C(=O)O", "OC(=O)C1=C(OC(C)=O)C=CC=C1"],
    ["C[C@H](N)C(=O)O", "OC(=O)[C@@H](N)C", "N[C@@H](C)C(O)=O"],
    ["F/C=C/c1ccccc1", "c1ccc(cc1)/C=C/F", "F/C=C/C1=CC=CC=C1"],
]


@pytest.mark.parametrize("spellings", SPELLINGS)
def test_structure_keys_do_not_depend_on_the_spelling(spellings):
    mols = [chematic.from_smiles(s) for s in spellings]
    assert len({m.standard_inchikey for m in mols}) == 1
    assert len({m.rdkit_smiles for m in mols}) == 1


def test_native_smiles_keeps_the_aromatic_or_kekule_form():
    aromatic = chematic.from_smiles("c1ccccc1")
    kekule = chematic.from_smiles("C1=CC=CC=C1")
    assert aromatic.smiles != kekule.smiles
    assert not chematic.are_identical(aromatic, kekule)
    assert chematic.mol_hash(aromatic) != chematic.mol_hash(kekule)
    # Atom order alone does not change it.
    assert chematic.from_smiles("Oc1ccccc1C").smiles == chematic.from_smiles("Cc1ccccc1O").smiles


def test_structure_keys_keep_different_molecules_apart():
    pairs = [("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"), ("F/C=C/F", r"F/C=C\F"), ("CCO", "COC")]
    for a, b in pairs:
        x, y = chematic.from_smiles(a), chematic.from_smiles(b)
        assert x.standard_inchikey != y.standard_inchikey
        assert x.rdkit_smiles != y.rdkit_smiles
