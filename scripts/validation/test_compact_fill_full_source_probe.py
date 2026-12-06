import importlib.util
from pathlib import Path

import pytest

pytest.importorskip('chematic')
Chem = pytest.importorskip('rdkit.Chem')
spec = importlib.util.spec_from_file_location(
    'compact_fill_full_source_probe', Path(__file__).with_name('compact_fill_full_source_probe.py'))
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def test_pairwise_screen_uses_primary_and_fill_thresholds():
    mol = Chem.MolFromSmiles('CCCO')
    coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.1, 1.0, 0.0], [1.3, 1.2, 1.0]]
    identical = [{'coordinates': coords}, {'coordinates': coords}]
    primary = probe.pairwise_screen(mol, identical, primary_count=2)
    filled = probe.pairwise_screen(mol, identical, primary_count=1)
    assert len(primary) == len(filled) == 1
    assert primary[0]['threshold'] == 1.0
    assert filled[0]['threshold'] == 0.5
    assert primary[0]['rms'] == pytest.approx(0.0, abs=1e-7)
    assert filled[0]['rms'] == pytest.approx(0.0, abs=1e-7)
