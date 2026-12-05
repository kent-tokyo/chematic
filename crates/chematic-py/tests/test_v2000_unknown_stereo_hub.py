"""Exercise the 3D MOL writer without the SDF source-retention shortcut."""
from pathlib import Path
import chematic


def test_3d_writer_keeps_explicit_unknown_double_bond():
    root = Path(__file__).resolve().parents[3]
    source = (root / 'crates/chematic-mol/tests/fixtures/rdkit_unknown_alkene_3d_v2000.mol').read_text(encoding='utf-8')
    mol, _, coords = chematic.from_mol_block_with_coords_3d(source)
    converted = mol.to_sdf_with_charges(coords, [0.0] * len(coords))
    assert '  2  3  2  3' in converted.splitlines()
