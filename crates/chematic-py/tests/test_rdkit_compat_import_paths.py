"""The import paths and descriptor modules of ``rdkit_compat`` (no RDKit needed)."""

import chematic
import pytest
from chematic import rdkit_compat
from chematic.rdkit_compat import Chem, DataStructs
from chematic.rdkit_compat.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors
from chematic.rdkit_compat.Chem.Descriptors import MolWt

_ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


def test_rdkit_import_paths_resolve_to_the_compat_objects():
    assert Chem is rdkit_compat
    assert AllChem is rdkit_compat.AllChem
    assert DataStructs is rdkit_compat.DataStructs
    assert MolWt is Descriptors.MolWt


def test_every_rdkit_descriptor_has_a_function():
    mol = Chem.MolFromSmiles(_ASPIRIN)
    native = chematic.from_smiles(_ASPIRIN).apply_aromaticity("rdkit_like").rdkit_descriptors()
    assert [name for name, _ in Descriptors.descList] == list(chematic.RDKIT_DESCRIPTOR_NAMES)
    values = Descriptors.CalcMolDescriptors(mol)
    assert values.keys() == native.keys()
    for name, value in values.items():
        assert value == pytest.approx(native[name], nan_ok=True), name
    assert isinstance(Descriptors.RingCount(mol), int)
    assert isinstance(Descriptors.BertzCT(mol), float)


def test_values_are_rdkits():
    # RDKit 2026.09.3
    mol = Chem.MolFromSmiles(_ASPIRIN)
    assert MolWt(mol) == pytest.approx(180.159, abs=1e-3)
    assert Crippen.MolLogP(mol) == pytest.approx(1.3101, abs=1e-4)
    assert rdMolDescriptors.CalcMolFormula(mol) == "C9H8O4"
    cage = Chem.MolFromSmiles("C1CC2CCC1CC2")
    assert rdMolDescriptors.CalcNumRings(cage) == 3
    assert cage.GetRingInfo().NumRings() == 3


def test_ring_closure_bonds_are_indexed_as_in_rdkit():
    mol = Chem.MolFromSmiles("C1CC1C")
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    assert bonds == [(0, 1), (1, 2), (2, 3), (2, 0)]


def test_new_atom_and_empty_numpy_destination():
    np = pytest.importorskip("numpy")
    editable = Chem.RWMol(Chem.MolFromSmiles("CC"))
    oxygen = editable.AddAtom(Chem.Atom(8))
    editable.AddBond(1, oxygen, Chem.BondType.SINGLE)
    assert [a.GetSymbol() for a in editable.GetMol().GetAtoms()] == ["C", "C", "O"]
    bits = rdMolDescriptors.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(_ASPIRIN), 2)
    dest = np.zeros((0,), dtype=np.int8)
    DataStructs.ConvertToNumpyArray(bits, dest)
    assert dest.shape == (2048,) and dest.sum() == bits.GetNumOnBits()


def test_ring_count_of_a_small_bridged_cage_is_rdkits():
    mol = Chem.MolFromSmiles("C[C@]12CCC(=O)C3[C@H]1CCC(=O)C23")
    assert mol.GetRingInfo().NumRings() == 5
    assert Chem.rdMolDescriptors.CalcNumRings(mol) == 5
