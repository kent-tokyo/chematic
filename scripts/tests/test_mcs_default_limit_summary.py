import importlib.util
from pathlib import Path
import copy
import pytest
import subprocess
import sys


path = Path(__file__).resolve().parents[1] / 'validation' / 'mcs_default_limit_summary.py'
spec = importlib.util.spec_from_file_location('mcs_limit_summary', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_completion_and_joint_percentiles_include_only_completed_pairs():
    rows = [
        {'status': 'match', 'reference_canceled': False, 'chematic_s': 1.0, 'rdkit_s': 2.0},
        {'status': 'limit', 'reference_canceled': False, 'chematic_s': 3.0, 'rdkit_s': 4.0},
        {'status': 'match', 'reference_canceled': True, 'chematic_s': 5.0, 'rdkit_s': 6.0},
        {'status': 'match', 'reference_canceled': False, 'rdkit_canceled_at_limit': True,
         'chematic_s': 7.0, 'rdkit_s': 8.0},
    ]
    result = module.stats(rows)
    assert (result['chematic_completed'], result['rdkit_completed'], result['both_completed']) == (3, 2, 1)
    assert result['both_completed_chematic_s']['p95'] == 1.0
    assert result['both_completed_rdkit_s']['p95'] == 2.0
    assert [r['status'] for r in result['resource_limit_examples']] == ['limit']
    assert result['timeout_examples'] == []


@pytest.mark.parametrize('change', [
    {'status': 'unexpected'}, {'reference_canceled': 'false'},
    {'rdkit_canceled_at_limit': 1}, {'chematic_s': float('nan')},
    {'rdkit_s': -1}, {'rdkit_s': True},
])
def test_invalid_evidence_is_rejected(change):
    row = {'status': 'match', 'reference_canceled': False, 'chematic_s': 1.0, 'rdkit_s': 2.0}
    row.update(copy.deepcopy(change))
    with pytest.raises(ValueError):
        module.stats([row])


def test_missing_input_does_not_publish_empty_summary(tmp_path):
    results = tmp_path / 'results'
    results.mkdir()
    proc = subprocess.run([sys.executable, str(path), str(tmp_path)], capture_output=True, text=True)
    assert proc.returncode != 0 and 'no MCS result files' in proc.stderr
    assert not (results / 'timing.json').exists()


def test_rdkit_timeout_does_not_hide_completed_chematic_search():
    rows = [
        {'status': 'timeout', 'timed_out': False, 'reference_canceled': True,
         'chematic_s': 1.0, 'rdkit_s': 10.0},
        {'status': 'timeout', 'timed_out': True, 'reference_canceled': True,
         'chematic_s': 10.0, 'rdkit_s': 10.0},
    ]
    result = module.stats(rows)
    assert result['chematic_completed'] == 1
    assert result['chematic_timeout'] == 1
    assert result['rdkit_completed'] == 0
    del rows[0]['timed_out']
    with pytest.raises(ValueError, match='ambiguous'):
        module.stats(rows)
