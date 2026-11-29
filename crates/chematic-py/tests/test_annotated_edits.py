"""Metadata-preserving edits (docs/reference/metadata-preserving-edits.md)."""
import random

import pytest

import chematic
from chematic import AnnotatedMol


def make_doc():
    mol = chematic.from_smiles("N[C@@H](C)C(=O)O")
    doc = AnnotatedMol(mol)
    doc.set_property("_Name", "alanine")
    doc.set_property("activity", "1.5")
    for i in range(doc.atom_count):
        doc.set_atom_property(i, "id", str(i))
    for i in range(doc.bond_count):
        doc.set_bond_property(i, "bid", str(i))
    doc.add_conformer([(float(i), 2.0 * i, 0.5 * i) for i in range(doc.atom_count)])
    doc.add_sgroup("SUP", [3, 4, 5], fields=[("label", "COOH")])
    doc.add_sgroup("DAT", [0], parent=0)
    return doc


def snapshot(doc):
    return (
        doc.properties,
        [doc.atom_properties(i) for i in range(doc.atom_count)],
        [doc.bond_properties(i) for i in range(doc.bond_count)],
        doc.conformers,
        doc.sgroups,
        [doc.atom_source(i) for i in range(doc.atom_count)],
        [doc.bond_source(i) for i in range(doc.bond_count)],
        doc.mol.smiles,
    )


def test_identity_renumber_is_a_no_op():
    # RDKit's RenumberAtoms drops molecule properties and S-groups here.
    doc = make_doc()
    out, outcome = doc.renumber_atoms(list(range(doc.atom_count)))
    assert snapshot(out) == snapshot(doc)
    assert outcome["dropped_sgroups"] == []
    assert out.get_property("_Name") == "alanine"
    assert out.mol.GetProp("_Name") == "alanine"


def test_permutation_round_trip_and_traceability():
    doc = make_doc()
    rng = random.Random(7)
    for _ in range(50):
        order = list(range(doc.atom_count))
        rng.shuffle(order)
        moved, outcome = doc.renumber_atoms(order)
        assert moved.mol.smiles == doc.mol.smiles
        for new, old in enumerate(order):
            assert outcome["atom_map"][old] == new
            assert moved.atom_properties(new) == [("id", str(old))]
            assert moved.atom_source(new) == (0, old)
            assert moved.conformers[0][1][new] == doc.conformers[0][1][old]
        inverse = [0] * len(order)
        for new, old in enumerate(order):
            inverse[old] = new
        back, _ = moved.renumber_atoms(inverse)
        assert snapshot(back) == snapshot(doc)


def test_remove_equals_extract_complement_and_reports_sgroups():
    doc = make_doc()
    removed, outcome = doc.remove_atoms([0, 1])
    kept, _ = doc.extract_atoms([2, 3, 4, 5])
    assert snapshot(removed) == snapshot(kept)
    assert outcome["atom_map"][:2] == [None, None]
    assert outcome["dropped_sgroups"] == [1]
    assert removed.sgroups[0][0] == "SUP"


def test_insert_then_remove_restores():
    doc = make_doc()
    guest = AnnotatedMol(chematic.from_smiles("CO"), 1)
    guest.add_conformer([(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)])
    joined, outcome = doc.insert_molecule(guest)
    n = doc.atom_count
    assert outcome["atom_map"] == [n, n + 1]
    assert joined.atom_source(n) == (1, 0)
    back, _ = joined.remove_atoms([n, n + 1])
    assert snapshot(back) == snapshot(doc)


def test_replace_and_refusals_leave_input_unchanged():
    doc = make_doc()
    before = snapshot(doc)
    s = doc.replace_atom_element(0, "S")
    assert s.atom_properties(0) == doc.atom_properties(0)
    assert s.sgroups == doc.sgroups
    with pytest.raises(ValueError):
        doc.renumber_atoms([0, 0, 1, 2, 3, 4])
    with pytest.raises(ValueError):
        doc.remove_atoms([99])
    with pytest.raises(ValueError):
        doc.insert_molecule(AnnotatedMol(chematic.from_smiles("C")))
    with pytest.raises(ValueError):
        doc.add_conformer([(0.0, 0.0, 0.0)])
    with pytest.raises(ValueError):
        doc.add_sgroup("SUP", [], parent=5)
    with pytest.raises(IndexError):
        doc.set_atom_property(99, "k", "v")
    with pytest.raises(ValueError):
        doc.replace_atom_element(0, "Xx")
    assert snapshot(doc) == before
    assert "AnnotatedMol(atoms=6" in repr(doc)
