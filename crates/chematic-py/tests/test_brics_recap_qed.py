"""RDKit-compatible BRICS/RECAP and QED components (reference values from
RDKit 2026.09.3 docstrings and outputs)."""

import math

import pytest

import chematic as cm


def test_brics_decompose_matches_rdkit_docstring():
    m = cm.from_smiles("CCCOCc1cc(c2ncccc2)ccc1")
    assert cm.brics_decompose(m) == [
        "[14*]c1ccccn1", "[16*]c1cccc([16*])c1", "[3*]O[3*]", "[4*]CCC", "[4*]C[8*]",
    ]
    m = cm.from_smiles("CCCOCC")
    assert cm.brics_decompose(m, keep_non_leaf_nodes=True) == [
        "CCCOCC", "[3*]OCC", "[3*]OCCC", "[3*]O[3*]", "[4*]CC", "[4*]CCC",
    ]
    assert cm.brics_decompose(m, keep_non_leaf_nodes=True, min_fragment_size=3) == [
        "CCCOCC", "[3*]OCC", "[4*]CCC",
    ]
    assert cm.brics_decompose(m, min_fragment_size=2) == [
        "[3*]OCC", "[3*]OCCC", "[4*]CC", "[4*]CCC",
    ]
    mols = cm.brics_decompose(m, return_mols=True)
    assert len(mols) == 3


def test_find_and_break_brics_bonds():
    m = cm.from_smiles("CCCOCCC(=O)c1ccccc1")
    bonds = cm.find_brics_bonds(m)
    assert bonds == [((3, 2), ("3", "4")), ((3, 4), ("3", "4")), ((6, 8), ("6", "16"))]
    assert cm.break_brics_bonds(m).rdkit_smiles == "[16*]c1ccccc1.[3*]O[3*].[4*]CCC.[4*]CCC([6*])=O"
    part = cm.break_brics_bonds(cm.from_smiles("CCCOCC"), [((3, 2), ("3", "4"))])
    assert part.rdkit_smiles == "[3*]OCC.[4*]CCC"
    with pytest.raises(ValueError):
        cm.break_brics_bonds(m, [((0, 5), ("3", "4"))])


def test_break_brics_bonds_keeps_stereo():
    m = cm.from_smiles("CN1CCC[C@H]1CN1CCN(Cc2ccncc2)CC1")
    assert cm.break_brics_bonds(m).rdkit_smiles == (
        "[13*][C@@H]1CCCN1C.[16*]c1ccncc1.[4*]C[8*].[4*]C[8*].[5*]N1CCN([5*])CC1"
    )


def test_recap_hierarchy():
    root = cm.recap_decompose(cm.from_smiles("C1CC1Oc1ccccc1-c1ncc(OC)cc1"))
    assert sorted(root.children) == [
        "*C1CC1", "*c1ccc(OC)cn1", "*c1ccccc1-c1ccc(OC)cn1", "*c1ccccc1OC1CC1",
    ]
    assert sorted(root.GetAllChildren()) == [
        "*C1CC1", "*c1ccc(OC)cn1", "*c1ccccc1*", "*c1ccccc1-c1ccc(OC)cn1", "*c1ccccc1OC1CC1",
    ]
    leaves = root.get_leaves()
    assert sorted(leaves) == ["*C1CC1", "*c1ccc(OC)cn1", "*c1ccccc1*"]
    assert leaves["*C1CC1"].get_ultimate_parents() == [root]
    assert cm.recap_decompose(cm.from_smiles("CCCOCCC")).children == {}
    leaves = cm.recap_decompose(cm.from_smiles("C1CCCCN1CCCC")).get_leaves()
    assert sorted(leaves) == ["*CCCC", "*N1CCCCC1"]


def test_reaction_smarts_tables():
    assert len(cm.recap_reaction_smarts()) == 12
    groups = cm.brics_reaction_smarts()
    assert len(groups) == 14 and sum(len(g) for g in groups) == 46


def test_qed_components_and_weights():
    m = cm.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    props = cm.qed_properties(m)
    assert props._fields == ("MW", "ALOGP", "HBA", "HBD", "PSA", "ROTB", "AROM", "ALERTS")
    assert props.HBD == 1.0 and props.AROM == 1.0
    assert cm.qed_score(m) == m.qed
    assert cm.qed_score(properties=props, weights="mean") == m.qed
    d = cm.qed_desirabilities(props)
    expected = math.exp(sum(math.log(x) for x in d) / 8)
    assert cm.qed_score(m, weights="none") == pytest.approx(expected, rel=1e-12)
    assert cm.qed_score(m, weights=cm.QEDproperties(*([1.0] * 8))) == cm.qed_score(m, weights="none")
    with pytest.raises(ValueError):
        cm.qed_score(m, weights=[1.0, 2.0])
    with pytest.raises(ValueError):
        cm.qed_score(None)
