"""`from_smiles_rdkit` reads a SMILES string the way RDKit does."""

import chematic
import pytest


def test_explicit_hydrogens_and_kekule_form_are_normalised() -> None:
    written = "[H]OC1=CC=CC=C1"
    mol = chematic.from_smiles_rdkit(written)
    assert mol.smiles == chematic.from_smiles_rdkit("Oc1ccccc1").smiles
    assert mol.has_substructure("[OX2]c1ccccc1")


def test_refusals_are_typed() -> None:
    with pytest.raises(chematic.ChematicInputError) as parse:
        chematic.from_smiles_rdkit("C1CC")
    assert parse.value.code == "smiles_parse"
    with pytest.raises(chematic.ChematicInputError) as sanitize:
        chematic.from_smiles_rdkit("c1cccc1")
    assert sanitize.value.code == "smiles_sanitization"
