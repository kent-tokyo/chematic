"""Molecule-as-query matching and RDKit-style substructure edits.

Expected values were checked against RDKit 2026.09.2 (``GetSubstructMatches``
with a ``MolFromSmiles`` query, ``DeleteSubstructs``, ``ReplaceSubstructs``,
``ReplaceSidechains``) by canonicalizing both outputs with RDKit.
"""
import pytest

import chematic
from chematic import rdkit_compat as Chem


def smi(mol):
    return mol.rdkit_smiles


def m(s):
    return chematic.from_smiles(s)


@pytest.mark.parametrize(
    "query,target,expected",
    [
        ("C", "c1ccccc1", [[0], [1], [2], [3], [4], [5]]),
        ("OC", "CCO", [[2, 1]]),
        ("*C", "CCO", []),
        ("[13CH3]C", "C[13CH3]", [[1, 0]]),
        ("CO", "C[O-]", [[0, 1]]),
        ("C[O-]", "CO", []),
        ("C=C", "c1ccccc1", []),
        ("C1=CC=CC=C1", "c1ccccc1O", [[0, 1, 2, 3, 4, 5]]),
    ],
)
def test_mol_substruct_matches_follow_rdkit_mol_queries(query, target, expected):
    assert chematic.mol_substruct_matches(m(target), m(query)) == expected
    assert chematic.has_mol_substruct(m(target), m(query)) == bool(expected)


def test_uniquify_and_max_matches():
    benzene = m("c1ccccc1")
    assert len(chematic.mol_substruct_matches(benzene, benzene)) == 1
    assert len(chematic.mol_substruct_matches(benzene, benzene, uniquify=False)) == 12
    assert len(chematic.mol_substruct_matches(benzene, benzene, False, 5)) == 5


def test_delete_substructs():
    assert smi(chematic.delete_substructs(m("c1ccccc1C(=O)O"), "C(=O)[OH]")) == "c1ccccc1"
    salt = m("CC(=O)O.[Na+].[Cl-]")
    assert smi(chematic.delete_substructs(salt, m("[Cl-]"))) == "CC(=O)O.[Na+]"
    assert smi(chematic.delete_substructs(m("CCO.CC"), m("CC"), only_frags=True)) == "CCO"
    assert smi(chematic.delete_substructs(m("CCO.CC"), m("CC"))) == "O"


def test_delete_unchanged_result_has_independent_properties():
    source = m("CCO")
    source.SetProp("name", "source")
    for result in (
        chematic.delete_substructs(source, m("N")),
        chematic.delete_substructs(source, m("CC"), only_frags=True),
    ):
        assert result is not source
        assert result.smiles == source.smiles
        assert not result.HasProp("name")
        result.SetProp("name", "result")
        assert source.GetProp("name") == "source"


def test_replace_substructs():
    out = chematic.replace_substructs(m("OCCOCCO"), m("O"), m("N"))
    assert [smi(x) for x in out] == ["NCCOCCO", "OCCNCCO", "NCCOCCO"]
    out = chematic.replace_substructs(m("OCCOCCO"), m("O"), m("N"), replace_all=True)
    assert [smi(x) for x in out] == ["NCCNCCN"]
    out = chematic.replace_substructs(m("CCO"), m("O"), m("NC"), replacement_connection_point=1)
    assert [smi(x) for x in out] == ["CCCN"]
    with pytest.raises(ValueError):
        chematic.replace_substructs(m("CCO"), m("O"), m("N"), replacement_connection_point=3)
    # No match: one unchanged copy.
    assert [smi(x) for x in chematic.replace_substructs(m("CCO"), "N", m("O"))] == ["CCO"]


def test_replace_substructs_preserves_stereocentre_configuration():
    (out,) = chematic.replace_substructs(m("Cl[C@H](C)CC"), m("Cl"), m("Br"))
    assert smi(out) == smi(m("Br[C@H](C)CC")) == "CC[C@@H](C)Br"


def test_replace_sidechains():
    out = chematic.replace_sidechains(m("BrCCc1cncnc1C(=O)O"), m("c1cncnc1"))
    assert smi(out) == "[1*]c1cncnc1[2*]"
    assert smi(chematic.replace_sidechains(m("c1ccccc1[N+](=O)[O-]"), "c1ccccc1")) == "[1*+]c1ccccc1"
    assert chematic.replace_sidechains(m("CCO"), m("N")) is None


def test_query_type_is_checked():
    with pytest.raises(TypeError):
        chematic.delete_substructs(m("CCO"), 3)
    with pytest.raises(ValueError):
        chematic.delete_substructs(m("CCO"), "[")


def test_rdkit_compat_wrappers():
    mol = Chem.MolFromSmiles("CCO")
    assert Chem.MolFromSmiles("c1ccccc1").HasSubstructMatch(Chem.MolFromSmiles("C"))
    assert mol.GetSubstructMatches(Chem.MolFromSmiles("OC")) == ((2, 1),)
    assert mol.GetSubstructMatch(Chem.MolFromSmiles("OC")) == (2, 1)
    out = Chem.DeleteSubstructs(Chem.MolFromSmiles("c1ccccc1Cl"), Chem.MolFromSmarts("Cl"))
    assert out._mol.rdkit_smiles == "c1ccccc1"
    out = Chem.AllChem.ReplaceSubstructs(mol, Chem.MolFromSmiles("O"), Chem.MolFromSmiles("N"))
    assert [x._mol.rdkit_smiles for x in out] == ["CCN"]
    core = Chem.ReplaceSidechains(Chem.MolFromSmiles("Oc1ccccc1"), Chem.MolFromSmiles("c1ccccc1"))
    assert core._mol.rdkit_smiles == "[1*]c1ccccc1"
    assert Chem.ReplaceSidechains(mol, Chem.MolFromSmiles("N")) is None
    chiral = Chem.MolFromSmiles("C[C@H](O)CC")
    assert Chem.DeleteSubstructs(
        chiral, Chem.MolFromSmiles("C[C@@H](O)CC"), useChirality=True
    )._mol.atom_count == 5
    assert Chem.DeleteSubstructs(
        chiral, Chem.MolFromSmiles("C[C@H](O)CC"), useChirality=True
    )._mol.atom_count == 0


# Expected values: RDKit 2026.09.2 ``GetSubstructMatches(q, useChirality=True)``.
@pytest.mark.parametrize(
    "query, target, expected",
    [
        ("C[C@H](O)N", "C[C@H](O)N", [[0, 1, 2, 3]]),
        ("C[C@H](O)N", "C[C@@H](O)N", []),
        ("C[C@H](O)N", "CC(O)N", []),
        ("CC(O)N", "C[C@@H](O)N", [[0, 1, 2, 3]]),
        ("N[C@@H](O)C", "C[C@H](O)N", [[3, 1, 2, 0]]),
        ("C[C@H](O)N", "C[C@](O)(N)Cl", [[0, 1, 2, 3]]),
        ("F/C=C/F", "F/C=C\\F", []),
        ("F/C=C/F", "F/C=C/F", [[0, 1, 2, 3]]),
        ("C[C@H](C)O", "CC(C)O", [[0, 1, 2, 3]]),
    ],
)
def test_mol_substruct_matches_use_chirality(query, target, expected):
    got = chematic.mol_substruct_matches(
        chematic.from_smiles(target), chematic.from_smiles(query), use_chirality=True
    )
    assert got == expected
    assert chematic.has_mol_substruct(
        chematic.from_smiles(target), chematic.from_smiles(query), use_chirality=True
    ) == bool(expected)
    compat = Chem.MolFromSmiles(target).GetSubstructMatches(
        Chem.MolFromSmiles(query), useChirality=True
    )
    assert [list(m) for m in compat] == expected
