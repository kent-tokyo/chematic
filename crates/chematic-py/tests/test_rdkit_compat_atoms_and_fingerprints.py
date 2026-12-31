"""Atom/Bond perception readers and fingerprint entry points of rdkit_compat.

The expected values are RDKit 2026.09.3's.
"""

import pytest

from chematic import rdkit_compat as Chem
from chematic.rdkit_compat import DataStructs, Descriptors, MACCSkeys, rdFingerprintGenerator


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
    assert Chem.RDKFingerprint(mol, fpSize=1024).GetNumBits() == 1024
    with pytest.raises(NotImplementedError):
        rdFingerprintGenerator.GetAtomPairGenerator(use2D=False)
    with pytest.raises(TypeError):
        rdFingerprintGenerator.GetAtomPairGenerator(atomInvariantsGenerator=None)


def test_similarities_of_empty_vectors_match_rdkit():
    empty = Chem.ExplicitBitVect(16)
    assert DataStructs.TanimotoSimilarity(empty, empty) == 0.0
    assert DataStructs.CosineSimilarity(empty, empty) == 0.0
    with pytest.raises(ValueError):
        DataStructs.CosineSimilarity(empty, Chem.ExplicitBitVect(8))


def test_import_path():
    from chematic.rdkit_compat.Chem import MACCSkeys as imported

    assert imported is MACCSkeys


def test_count_fingerprints():
    mol = Chem.MolFromSmiles("CCOCC")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    counts = generator.GetCountFingerprint(mol)
    assert counts.GetLength() == 1024
    sparse = generator.GetSparseCountFingerprint(mol)
    assert counts.GetTotalVal() == sparse.GetTotalVal()
    assert generator.GetCountFingerprintAsNumPy(mol).sum() == counts.GetTotalVal()
    assert DataStructs.TanimotoSimilarity(counts, counts) == 1.0
    assert DataStructs.DiceSimilarity(counts, counts, returnDistance=True) == 0.0


def test_atom_and_ring_queries():
    mol = Chem.MolFromSmiles("Cc1ccccc1")
    info = mol.GetRingInfo()
    assert info.MinAtomRingSize(0) == 0 and info.MinAtomRingSize(1) == 6
    assert info.AreAtomsInSameRingOfSize(1, 4, 6)
    atom = mol.GetAtomWithIdx(idx=0)
    atom.SetProp("note", "methyl")
    assert mol.GetAtomWithIdx(0).GetPropsAsDict() == {"note": "methyl"}
    assert not atom.HasProp("missing")
    with pytest.raises(NotImplementedError):
        atom.GetProp("_CIPCode")
    assert mol.GetNumAtoms(onlyExplicit=False) == 15
    assert len(mol.GetAromaticAtoms()) == 6


def test_non_unique_matches():
    mol = Chem.MolFromSmiles("c1ccccc1")
    query = Chem.MolFromSmarts("c1ccccc1")
    assert len(mol.GetSubstructMatches(query)) == 1
    assert len(mol.GetSubstructMatches(query, uniquify=False)) == 12


def test_smiles_options_and_replacements():
    mol = Chem.MolFromSmiles("{Ph}O", replacements={"{Ph}": "c1ccccc1"})
    assert mol.GetNumAtoms() == 7
    assert Chem.MolToSmiles(mol, rootedAtAtom=6).startswith("O")
    assert Chem.CanonSmiles("C[C@H](N)O", useChiral=0) == "CC(N)O"


def test_heavy_only_weights():
    mol = Chem.MolFromSmiles("CCO")
    assert Descriptors.MolWt(mol, onlyHeavy=True) == pytest.approx(40.021, abs=1e-3)
    assert Descriptors.ExactMolWt(mol, onlyHeavy=True) == pytest.approx(39.9949, abs=1e-4)
