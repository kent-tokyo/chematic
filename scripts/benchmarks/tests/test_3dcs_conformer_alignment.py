"""Do not report success when conformer energy records are incomplete."""
import importlib.util
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location('eval_3dcs_alignment', ROOT / 'evaluate_3dcs_chirality.py')
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_conformer_status_and_energy_counts_are_equal():
    out = {'optimized': ['a', 'b'], 'opt_status': [0, 1]}
    assert list(mod.aligned_conformers(out, [1.0, None])) == [('a', 0, 1.0), ('b', 1, None)]
    with pytest.raises(ValueError):
        list(mod.aligned_conformers(out, [1.0]))
    with pytest.raises(ValueError):
        list(mod.aligned_conformers(out, [1.0, None, 2.0]))
