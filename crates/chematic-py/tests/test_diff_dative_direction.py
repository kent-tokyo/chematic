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
