import copy
import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / 'verify_python_index_snapshot.py'
spec = importlib.util.spec_from_file_location('verify_snapshot', PATH)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def record(phase):
    result = {key: 'same' for key in module.MATCH_FIELDS}
    result.update(threshold=0.7, snapshot_bytes=200)
    result.update(schema='chematic-python-snapshot-bench/1', phase=phase, input_rows=2, indexed=2, failed_indices=[], query_rows=[0], results=[[[0, 1.0]]],
                  build_ms=1 if phase == 'build' else None,
                  save_ms=2 if phase == 'build' else None,
                  load_ms=3 if phase == 'load' else None, peak_rss_bytes=100)
    return result


def test_summary_and_mismatch_rejection():
    build, load = record('build'), record('load')
    assert module.summarize([build, load])['median_ms'] == {'build_ms': 1, 'save_ms': 2, 'load_ms': 3}
    for field in ('input_sha256', 'snapshot_sha256', 'results', 'threshold'):
        bad = copy.deepcopy(load)
        bad[field] = 'different'
        with pytest.raises(ValueError, match=field):
            module.summarize([build, bad])
    with pytest.raises(ValueError, match='both'):
        module.summarize([build])
    load['load_ms'] = float('nan')
    with pytest.raises(ValueError, match='timing'):
        module.summarize([build, load])


@pytest.mark.parametrize('change', [
    {'results': []}, {'results': [None]}, {'results': [[[4, 1.0]]]},
    {'results': [[[0, float('nan')]]]}, {'results': [[[0, 1.0], [0, 1.0]]]},
    {'failed_indices': [0]}, {'query_rows': [2]}, {'indexed': 3},
    {'threshold': True}, {'threshold': -0.1}, {'threshold': 1.1},
    {'snapshot_bytes': 0}, {'snapshot_bytes': True},
    {'results': [[[0, 0.6]]]}, {'results': [[[0, 0.8], [1, 0.9]]]},
])
def test_identical_incomplete_evidence_is_rejected(change):
    build, load = record('build'), record('load')
    build.update(change)
    load.update(copy.deepcopy(change))
    with pytest.raises(ValueError):
        module.summarize([build, load])


def test_query_timing_distribution_and_invalid_samples():
    build, load = record('build'), record('load')
    build['query_samples_ms'] = [1.0]
    load['query_samples_ms'] = [2.0]
    result = module.summarize([build, load])
    assert result['query_ms_by_phase']['load'] == {'samples': 1, 'median_ms': 2.0, 'p95_ms': 2.0}
    for invalid in ([], [True], [-1], [float('nan')], [None]):
        load['query_samples_ms'] = invalid
        with pytest.raises(ValueError, match='query timing'):
            module.summarize([build, load])


def test_native_extension_digest_cannot_change_between_runs():
    build, load = record('build'), record('load')
    build['native_sha256'] = load['native_sha256'] = 'a' * 64
    module.summarize([build, load])
    for value in ('b' * 64, 'bad', None):
        load['native_sha256'] = value
        with pytest.raises(ValueError, match='native extension'):
            module.summarize([build, load])
    del load['native_sha256']
    with pytest.raises(ValueError, match='native extension'):
        module.summarize([build, load])
