"""SubstructLibrary and TautomerQuery.

Expected values are RDKit 2026.09.2 ``rdSubstructLibrary.SubstructLibrary``
and ``rdTautomerQuery.TautomerQuery`` results for the same inputs.
"""
import pytest

import chematic

SMILES = ["c1ccccc1O", "CCO", "c1ccncc1", "CC(=O)O", "OCCc1ccccc1"]


def test_library_queries():
    lib = chematic.SubstructLibrary.from_smiles(SMILES)
    assert len(lib) == 5
    benzene = chematic.from_smiles("c1ccccc1")
    assert lib.get_matches(benzene) == [0, 4]
    assert lib.get_matches(benzene, max_results=1) == [0]
    assert lib.get_matches("[OX2H]") == [0, 1, 3, 4]
    assert lib.get_matches(chematic.from_smiles("N")) == [2]
    assert lib.count_matches(benzene) == 2
    assert lib.has_match("Cl") is False
    assert lib.get_mol(1).rdkit_smiles == "CCO"
    with pytest.raises(IndexError):
        lib.get_mol(5)
    assert "5 molecules" in repr(lib)


def test_library_add_and_constructor():
    lib = chematic.SubstructLibrary([chematic.from_smiles(s) for s in SMILES[:2]])
    assert lib.add_mol(chematic.from_smiles("c1ccncc1")) == 2
    assert lib.get_matches(chematic.from_smiles("c1ccncc1")) == [2]
    assert len(chematic.SubstructLibrary()) == 0
    with pytest.raises(ValueError):
        chematic.SubstructLibrary.from_smiles(["C1CC"])
    with pytest.raises(TypeError):
        lib.get_matches(3)


def test_tautomer_query():
    tq = chematic.TautomerQuery(chematic.from_smiles("Oc1ccccn1"))
    assert len(tq.tautomers()) >= 2
    pyridone = chematic.from_smiles("O=c1cccc[nH]1")
    assert tq.substruct_matches(pyridone) == [[0, 1, 2, 3, 4, 5, 6]]
    assert tq.is_substruct_of(pyridone)
    assert not tq.is_substruct_of(chematic.from_smiles("c1ccccc1"))
    assert chematic.mol_substruct_matches(pyridone, chematic.from_smiles("Oc1ccccn1")) == []
    assert "tautomers" in repr(tq)


def test_substruct_library_use_chirality():
    lib = chematic.SubstructLibrary(
        [chematic.from_smiles(s) for s in ("C[C@H](O)N", "C[C@@H](O)N", "CC(O)N")]
    )
    query = chematic.from_smiles("C[C@H](O)N")
    assert lib.get_matches(query) == [0, 1, 2]
    assert lib.get_matches(query, use_chirality=True) == [0]
    assert lib.get_matches("C[C@H](O)N", use_chirality=True) == [0]
    assert lib.count_matches(query, use_chirality=True) == 1
    assert lib.has_match(chematic.from_smiles("C[C@@H](O)N"), use_chirality=True)


def test_tautomer_query_use_chirality():
    tq = chematic.TautomerQuery(chematic.from_smiles("C[C@H](F)CCC(=O)C"))
    same = chematic.from_smiles("C[C@H](F)CCC(=O)C")
    mirror = chematic.from_smiles("C[C@@H](F)CCC(=O)C")
    assert tq.is_substruct_of(mirror)
    assert tq.is_substruct_of(same, use_chirality=True)
    assert not tq.is_substruct_of(mirror, use_chirality=True)
    assert tq.substruct_matches(mirror, use_chirality=True) == []
    # Stereo on a tautomerically labile atom is ignored, as in RDKit.
    labile = chematic.TautomerQuery(chematic.from_smiles("C[C@H](N)C(=O)C"))
    assert labile.is_substruct_of(chematic.from_smiles("C[C@@H](N)C(=O)C"), use_chirality=True)


SET_PATTERNS = ["[OX2H]", "c1ccccc1", "C(=O)[OH]", "[#7]", "Cl", "[C&H2&D2&+0]-O", "[$(C=O)]O"]


def test_smarts_set_matches_per_pattern_search():
    patterns = SET_PATTERNS
    s = chematic.SmartsSet(patterns)
    assert len(s) == len(patterns)
    assert "7 patterns" in repr(s)
    smiles = SMILES + ["C1=CC=CC=C1", "ClCCN", "OC(=O)c1ccccc1"]
    mols = [chematic.from_smiles(x) for x in smiles]
    for mol in mols:
        expected = [i for i, p in enumerate(patterns) if mol.has_substructure(p)]
        assert s.get_matches(mol) == expected
        assert s.has_match(mol) == bool(expected)
        assert set(expected) <= set(s.screen(mol))
    expected_all = [s.get_matches(m) for m in mols]
    assert s.get_matches_many(mols) == expected_all
    assert s.get_matches_many(mols, n_threads=2) == expected_all
    assert s.get_matches_smiles(smiles + ["C1CC"]) == expected_all + [None]
    assert s.get_matches_smiles(smiles + ["C1CC"], n_threads=2) == expected_all + [None]
    for threads in (0, 1):
        assert s.get_matches_many(mols, n_threads=threads) == expected_all
        assert s.get_matches_smiles(smiles + ["C1CC"], n_threads=threads) == expected_all + [None]
        assert s.get_matches_many([], n_threads=threads) == []
        assert s.get_matches_smiles([], n_threads=threads) == []
    # Kekulé benzene matches the aromatic pattern through perception.
    assert 1 in s.get_matches(chematic.from_smiles("C1=CC=CC=C1"))


def test_smarts_set_errors_and_options():
    with pytest.raises(ValueError, match="pattern 1"):
        chematic.SmartsSet(["C", "C(", "N"])
    chiral = chematic.SmartsSet(["[C@H](N)C(=O)O"], use_chirality=True)
    plain = chematic.SmartsSet(["[C@H](N)C(=O)O"])
    l_ala = chematic.from_smiles("N[C@@H](C)C(=O)O")
    assert plain.get_matches(l_ala) == [0]
    expected = [0] if l_ala.has_substructure("[C@H](N)C(=O)O", use_chirality=True) else []
    assert chiral.get_matches(l_ala) == expected
    for threads in (0, 1, 2):
        assert chiral.get_matches_many([l_ala], n_threads=threads) == [expected]
        assert chiral.get_matches_smiles(["N[C@@H](C)C(=O)O"], n_threads=threads) == [expected]
