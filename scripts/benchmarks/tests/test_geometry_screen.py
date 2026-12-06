import importlib.util
from pathlib import Path
import sys

from rdkit import Chem
from rdkit.Chem import AllChem

directory = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(directory))
spec = importlib.util.spec_from_file_location('geometry_screen', directory / 'bench_3d_geometry_screen.py')
screen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(screen)


def heavy_coords(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    conf = mol.GetConformer()
    return [list(conf.GetAtomPosition(i)) for i in range(Chem.MolFromSmiles(smiles).GetNumAtoms())]


def test_heavy_atom_tetrahedron_mirror_and_flat_are_distinct():
    mol = Chem.MolFromSmiles('C[C@H](O)F')
    coords = heavy_coords('C[C@H](O)F')
    mirror = [[-x, y, z] for x, y, z in coords]
    flat = [[x, y, 0.0] for x, y, _ in coords]
    good, inverted, unknown = screen.geometry(mol, [coords, mirror, flat])
    assert good['stereo']['atoms'] == []
    assert inverted['stereo']['violated_atoms'] == [1]
    assert unknown['stereo']['unevaluable_atoms'] == [1]


def test_declared_double_bond_inversion_with_heavy_coordinates():
    mol = Chem.MolFromSmiles('F/C=C/F')
    good, inverted = screen.geometry(mol, [heavy_coords('F/C=C/F'), heavy_coords('F/C=C\\F')])
    assert good['stereo']['bonds'] == []
    assert inverted['stereo']['violated_bonds'] == [1]


def test_close_pairs_exclude_nearby_graph_neighbors():
    mol = Chem.MolFromSmiles('CCCCC')
    coords = [[0., 0., 0.], [10., 0., 0.], [20., 0., 0.], [30., 0., 0.], [0.1, 0., 0.]]
    assert [p['atoms'] for p in screen.close_heavy_pairs(mol, coords)] == [[0, 4]]
    coords[1] = coords[0]
    assert [p['atoms'] for p in screen.close_heavy_pairs(mol, coords)] == [[0, 4]]


def test_graph_order_check():
    _, matched = screen.graph_matches('C[C@H](O)F')
    assert matched
