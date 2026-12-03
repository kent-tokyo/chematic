"""RDKit extensions from the release after 2026.09: bond ring-count SMARTS
`@{n}`, CXSMARTS joint rings `jr:`, and the unified bridgehead definition."""

import pytest

import chematic


def test_bond_ring_count_smarts():
    naphthalene = chematic.from_smiles("c1ccc2ccccc2c1")
    assert len(naphthalene.find_cxsmarts_matches("*@{2}*")) == 1
    assert len(naphthalene.find_cxsmarts_matches("*@{1}*")) == 10
    assert len(naphthalene.find_cxsmarts_matches("*@{2-}*")) == 1
    assert len(naphthalene.find_cxsmarts_matches("c-,:;@{2}c |jr:0,1|")) == 1
    with pytest.raises(ValueError):
        naphthalene.find_cxsmarts_matches("*!@{2}*")


def test_joint_ring_cxsmarts():
    biphenyl = chematic.from_smiles("c1ccccc1-c1ccccc1")
    assert biphenyl.find_cxsmarts_matches("c~c |jr:0,-1|") in ([[5, 6]], [[6, 5]])
    assert biphenyl.find_cxsmarts_matches("c-c |jr:0,1|") == []
    assert len(biphenyl.find_cxsmarts_matches("c-,:c |jr:0,1|")) == 12


def test_bridgeheads():
    norbornane = chematic.from_smiles("C1CC2CCC1C2")
    assert norbornane.bridgehead_atoms() == [2, 5]
    ((a1, a2, r1, r2),) = norbornane.find_bridgeheads()
    assert (a1, a2) == (2, 5)
    assert sorted([sorted(r1), sorted(r2)]) == [[0, 1, 2, 5, 6], [2, 3, 4, 5, 6]]
    adamantane = chematic.from_smiles("C1C3CC2CC(CC1C2)C3")
    assert adamantane.bridgehead_atoms() == [1, 3, 5, 7]
    assert len(adamantane.find_bridgeheads(only_with_atoms=[1, 5])) == 5
    assert chematic.from_smiles("C12C3C4C1C5C2C3C45").bridgehead_atoms() == []
