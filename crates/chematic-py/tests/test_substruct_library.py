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
