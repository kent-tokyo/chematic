import chematic
import pytest


def test_cx_radical_lists_expose_every_atom():
    _, metadata = chematic.from_cxsmiles('[CH2]C[CH2] |^1:0,2|')
    assert metadata['atom_radicals'] == [1, None, 1]
    _, metadata = chematic.from_cxsmiles('[CH3].[CH3].[CH2].[CH2] |^1:0,1,^2:2,3|')
    assert metadata['atom_radicals'] == [1, 1, 2, 2]


def test_rdkit_generated_radical_list():
    Chem = pytest.importorskip('rdkit.Chem')
    molecule = Chem.MolFromSmiles('[CH2]C[CH2]')
    cx = Chem.MolToCXSmiles(molecule, canonical=False)
    _, metadata = chematic.from_cxsmiles(cx)
    assert cx.endswith('|^1:0,2|')
    assert metadata['atom_radicals'] == [1, None, 1]
