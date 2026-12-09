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


def test_subgraphs_and_canonical_ranks_match_rdkit():
    m = cm.from_smiles("CCC(C)C")
    assert m.rdkit_subgraphs_of_length(3) == [[0, 1, 3], [0, 1, 2], [1, 3, 2]]
    assert m.rdkit_unique_subgraphs_of_length(3) == [[0, 1, 3], [1, 3, 2]]
    assert m.rdkit_subgraphs_of_length(2, rooted_at_atom=0) == [[0, 1]]
    m = cm.from_smiles("OCC(C)C")
    ties = m.rdkit_canonical_rank_atoms(break_ties=False)
    assert ties[3] == ties[4]
    ranks = m.rdkit_canonical_rank_atoms()
    assert sorted(ranks) == list(range(5))


def test_pains_families():
    m = cm.from_smiles("O=C(C=Cc1ccc(O)c(O)c1)c1ccccc1")
    all_alerts = {n for n, _ in m.pains_alerts_detailed()}
    by_family = set()
    for fam in ("A", "B", "C"):
        by_family |= {n for n, _ in m.pains_alerts_detailed(families=[fam])}
    assert by_family == all_alerts
    with pytest.raises(ValueError):
        m.pains_alerts_detailed(families=["D"])


def test_ipc_exact():
    m = cm.from_smiles("c1ccccc1")
    assert cm.ipc_exact_coefficients(m) == [1, 0, -6, 0, 9, 0, -4]
    ipc, avg = cm.ipc_exact(m)
    assert ipc == pytest.approx(34.39946188043973, rel=1e-12)
    assert avg > 0
