import importlib.util
from pathlib import Path

import pytest

pytest.importorskip('chematic')
Chem = pytest.importorskip('rdkit.Chem')

spec = importlib.util.spec_from_file_location(
    'compact_fill_geometry_probe', Path(__file__).with_name('compact_fill_geometry_probe.py'))
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def test_contact_screen_excludes_graph_near_pairs_and_finds_remote_clash():
    mol = Chem.MolFromSmiles('CCCCC')
    points = [[0, 0, 0], [2, 0, 0], [4, 0, 0], [6, 0, 0], [0.1, 0, 0]]
    pairs = probe.contact_pairs(mol, points)
    assert [p['atoms'] for p in pairs] == [[0, 4]]
    assert pairs[0]['distance'] < pairs[0]['cutoff']


def test_graph_check_rejects_a_different_bond_order():
    import chematic
    c = chematic.from_smiles('CCO').add_hydrogens()
    same = Chem.AddHs(Chem.MolFromSmiles('CCO'))
    different = Chem.RWMol(same)
    different.GetBondBetweenAtoms(0, 1).SetBondType(Chem.BondType.DOUBLE)
    assert probe.verify_indexed_graph(c, same)
    assert not probe.verify_indexed_graph(c, different.GetMol())
