import importlib.util
from pathlib import Path
import sys

import pytest

pytest.importorskip('rdkit')
pytest.importorskip('chematic')
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
try:
    spec = importlib.util.spec_from_file_location('compare_stereo_layout_probe', ROOT / 'compare_stereo_layout_probe.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
finally:
    sys.path.pop(0)


def row():
    return {'row': 0, 'smiles': 'CC', 'atoms': [6, 6],
            'points': [[0.0, 0.0], [1.0, 0.0]], 'bonds': [[0, 1]]}


def test_identical_probe_rows_compare_without_differences():
    r = row()
    report = module.compare({0: r}, {0: r}, baseline_probe=True)
    assert report['counts']['rows'] == 1
    assert report['counts']['improved'] == report['counts']['worsened'] == 0
    assert report['differences'] == []


def test_missing_or_altered_rows_fail_closed():
    r = row()
    with pytest.raises(ValueError, match='missing'):
        module.compare({0: r}, {}, baseline_probe=True)
    bad = dict(r, smiles='CN')
    with pytest.raises(ValueError, match='different'):
        module.compare({0: r}, {0: bad}, baseline_probe=True)
    with pytest.raises(ValueError, match='empty'):
        module.compare({}, {}, baseline_probe=True)


def test_nonfinite_geometry_and_wrong_topology_are_rejected():
    r = row()
    with pytest.raises(ValueError, match='coordinates'):
        module.compare({0: r}, {0: dict(r, points=[[float('nan'), 0], [1, 0]])}, baseline_probe=True)
    with pytest.raises(ValueError, match='atom sequence'):
        module.compare({0: r}, {0: dict(r, atoms=[6, 7])}, baseline_probe=True)
    with pytest.raises(ValueError, match='topology'):
        module.compare({0: r}, {0: dict(r, bonds=[])}, baseline_probe=True)


def test_output_alias_recognizes_hard_links(tmp_path):
    path = tmp_path / 'input'
    path.write_text('data')
    alias = tmp_path / 'alias'
    alias.hardlink_to(path)
    assert module.aliases(path, alias)
