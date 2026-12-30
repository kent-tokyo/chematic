"""Atom/Bond perception readers and fingerprint entry points of rdkit_compat.

The expected values are RDKit 2026.09.3's.
"""

import pytest

from chematic import rdkit_compat as Chem
from chematic.rdkit_compat import DataStructs, MACCSkeys, rdFingerprintGenerator


def test_hybridization_chirality_and_valence():
    mol = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    atom = mol.GetAtomWithIdx(1)
    assert atom.GetHybridization() == Chem.HybridizationType.SP3
    assert atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CCW
    assert (atom.GetNumExplicitHs(), atom.GetNumImplicitHs(), atom.GetTotalValence()) == (1, 0, 4)
    assert [n.GetSymbol() for n in atom.GetNeighbors()] == ["C", "N", "C"]


def test_pyrrole_nitrogen_valence_and_perchlorate_charge():
    nitrogen = Chem.MolFromSmiles("c1cc[nH]c1").GetAtomWithIdx(3)
    assert nitrogen.GetTotalValence() == 3
    chlorine = Chem.MolFromSmiles("OCl(=O)(=O)=O").GetAtomWithIdx(1)
    assert chlorine.GetFormalCharge() == 3


def test_stereo_of_a_removed_centre_gives_an_implicit_hydrogen():
    mol = Chem.MolFromSmiles("Nc1ccc(C(=O)O[C@H]2C3CC4CC(C3)CC2C4)cc1")
    assert mol.GetAtomWithIdx(8).GetNumExplicitHs() == 0


def test_double_bond_stereo_and_conjugation():
    mol = Chem.MolFromSmiles("C/C=C/C=O")
    double = mol.GetBondBetweenAtoms(1, 2)
    assert double.GetStereo() == Chem.BondStereo.STEREOE
    assert double.GetStereoAtoms() == [0, 3]
    assert double.GetIsConjugated()
    assert mol.GetBondBetweenAtoms(0, 4) is None


def test_hydrogen_graph_atoms_are_not_guessed():
    mol = Chem.AddHs(Chem.MolFromSmiles("C"))
    with pytest.raises(NotImplementedError):
        mol.GetAtomWithIdx(0).GetHybridization()


def test_fingerprint_entry_points():
    mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
    keys = MACCSkeys.GenMACCSKeys(mol)
    assert keys.GetNumBits() == 167 and not keys.GetBit(0)
    for name in ("GetAtomPairGenerator", "GetTopologicalTorsionGenerator", "GetRDKitFPGenerator"):
        generator = getattr(rdFingerprintGenerator, name)(fpSize=2048)
        fp = generator.GetFingerprint(mol)
        assert fp.GetNumBits() == 2048
        assert generator.GetFingerprintAsNumPy(mol).sum() == fp.GetNumOnBits()
    with pytest.raises(NotImplementedError):
        Chem.RDKFingerprint(mol, fpSize=1024)
    with pytest.raises(TypeError):
        rdFingerprintGenerator.GetAtomPairGenerator(countSimulation=False)


def test_similarities_of_empty_vectors_match_rdkit():
    empty = Chem.ExplicitBitVect(16)
    assert DataStructs.TanimotoSimilarity(empty, empty) == 0.0
    assert DataStructs.CosineSimilarity(empty, empty) == 0.0
    with pytest.raises(ValueError):
        DataStructs.CosineSimilarity(empty, Chem.ExplicitBitVect(8))


def test_import_path():
    from chematic.rdkit_compat.Chem import MACCSkeys as imported

    assert imported is MACCSkeys
