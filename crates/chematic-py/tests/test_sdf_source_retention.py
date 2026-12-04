"""SDF source preservation retains annotations and repeated data fields."""
from pathlib import Path
import chematic


def test_sdf_to_sdf_retains_sgroups_and_duplicate_data_fields():
    root = Path(__file__).resolve().parents[3]
    mol = (root / 'crates/chematic-mol/tests/fixtures/annotated/sgroups_v2000.mol').read_text(encoding='utf-8')
    source = mol + '> <note>\nfirst\n\n> <note>\nsecond\n\n$$$$\n'
    assert chematic.convert(source, 'sdf', 'sdf') == source
