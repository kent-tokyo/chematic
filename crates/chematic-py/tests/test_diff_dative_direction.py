"""Molecule comparison retains donor-to-acceptor direction."""
import pytest
import chematic


@pytest.mark.parametrize("left,right", [
    ("[C]->[N]", "[C]<-[N]"),
    ("[O-]->[Cu+2]", "[O-]<-[Cu+2]"),
    ("[Na+]->[Cu+2]", "[Na+]<-[Cu+2]"),
])
def test_reversing_dative_bond_is_a_change(left, right):
    for a, b in [(left, right), (right, left)]:
        diff = chematic.diff_molecules(chematic.from_smiles(a), chematic.from_smiles(b))
        assert not diff["same"]
        assert {x["aspect"]: x["status"] for x in diff["aspects"]}["bond_orders"] == "changed"


@pytest.mark.parametrize("left,right", [
    ("[C]->[N]", "[N]<-[C]"),
    ("[O-]->[Cu+2]", "[Cu+2]<-[O-]"),
    ("[C]->[C]", "[C]<-[C]"),
])
def test_same_dative_graph_in_a_different_order(left, right):
    assert chematic.diff_molecules(chematic.from_smiles(left), chematic.from_smiles(right))["same"]


def test_charge_change_does_not_depend_on_target_atom_order():
    import itertools

    source = chematic.from_smiles("[C]->[C]->[C]")
    for text in ("[C]->[C]->[C-]", "[C-]->[C]->[C]"):
        target = chematic.from_smiles(text)
        for order in itertools.permutations(range(target.atom_count)):
            diff = chematic.diff_molecules(source, target.renumber_atoms(order))
            statuses = {a["aspect"]: a["status"] for a in diff["aspects"]}
            assert statuses["charges"] == "changed"
            assert statuses["bond_orders"] == "preserved", (text, order, diff)


@pytest.mark.parametrize("target", ["C1=CCC=CC1", "C1CCCCC1"])
def test_aromatic_bond_changes_are_not_hidden_by_kekule_normalization(target):
    for left, right in [("c1ccccc1", target), (target, "c1ccccc1")]:
        diff = chematic.diff_molecules(chematic.from_smiles(left), chematic.from_smiles(right))
        assert {a["aspect"]: a["status"] for a in diff["aspects"]}["bond_orders"] == "changed"


def test_charge_change_keeps_equivalent_aromatic_bonds():
    diff = chematic.diff_molecules(chematic.from_smiles("c1ccccc1[O-]"), chematic.from_smiles("C1=CC=CC=C1O"))
    statuses = {a["aspect"]: a["status"] for a in diff["aspects"]}
    assert statuses["bond_orders"] == "preserved"
    assert statuses["charges"] == "changed"


def test_aromatic_bond_comparison_is_stable_across_heterocyclic_permutations():
    import itertools

    cases = [
        ("c1cc[nH+]cc1", "C1=CC=NC=C1", "preserved"),
        ("c1ccccc1[O-]", "OC1=CC=CC=C1", "preserved"),
        ("c1cc[nH+]c1", "C1=CNC=C1", "preserved"),
        ("c1ccc2[nH+]cccc2c1", "C1=CC=C2N=CC=CC2=C1", "preserved"),
        ("c1cc[nH+]cc1", "C1CCNCC1", "changed"),
    ]
    checked = 0
    for source, target, expected in cases:
        left, right = chematic.from_smiles(source), chematic.from_smiles(target)
        for order in itertools.islice(itertools.permutations(range(right.atom_count)), 200):
            diff = chematic.diff_molecules(left, right.renumber_atoms(order))
            statuses = {aspect["aspect"]: aspect["status"] for aspect in diff["aspects"]}
            assert statuses["bond_orders"] == expected, (source, target, order, diff)
            assert statuses["charges"] == "changed", (source, target, order, diff)
            checked += 1
    assert checked == 920
