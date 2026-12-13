import copy
import importlib.util
import json
from pathlib import Path
import sys

import pytest

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
spec = importlib.util.spec_from_file_location('bench_exact_match_repro', SCRIPTS / 'bench_exact_match_repro.py')
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


def result():
    return {
        'schema': bench.SCHEMA, 'corpus_sha256': 'a' * 64, 'rows': 3, 'indexed': 3,
        'failed_indices': [], 'fingerprint': 'rdkit_ecfp4', 'threshold': 1.0,
        'positions': [0, 2], 'seed': 42, 'warmups': 1, 'repeats': 2, 'max_hits': 5,
        'threads': {key: '1' for key in bench.THREAD_KEYS}, 'platform': 'test',
        'machine': 'test', 'python': 'test', 'version': '1.3.5', 'wheel_sha256': 'b' * 64,
        'results': {'0': bench.validate_hits([(0, 1.0)], 3), '2': bench.validate_hits([(2, 1.0)], 3)},
        'timings_ns': {'0': [10, 20], '2': [30, 40]},
    }


def test_result_ids_and_order_are_independently_hashed():
    a = bench.validate_hits([(1, 1.), (2, 1.)], 3)
    b = bench.validate_hits([(2, 1.), (1, 1.)], 3)
    assert a['id_set_sha256'] == b['id_set_sha256']
    assert a['ordered_ids_sha256'] != b['ordered_ids_sha256']


@pytest.mark.parametrize('hits', [
    [(3, 1.)], [(-1, 1.)], [(True, 1.)], [(0, .9)], [(0, float('nan'))],
    [(0, float('inf'))], [(0, 1.), (0, 1.)],
])
def test_invalid_hits_rejected(hits):
    with pytest.raises(ValueError):
        bench.validate_hits(hits, 3)


def test_sample_selection_is_deterministic_and_excludes_failed_rows():
    assert bench.select_positions(10, [2, 3], 8, 42) == bench.select_positions(10, [2, 3], 8, 42)
    assert set(bench.select_positions(10, [2, 3], 8, 42)) == set(range(10)) - {2, 3}
    with pytest.raises(ValueError):
        bench.select_positions(10, [2, 3], 9, 42)


def test_nearest_rank_p95_and_median():
    assert bench.summarize(list(range(1, 21))) == {
        'count': 20, 'median_ns': 10.5, 'p95_ns': 19, 'min_ns': 1, 'max_ns': 20}
    with pytest.raises(ValueError):
        bench.summarize([])


def test_compare_identifies_mismatch_and_retains_paired_ratios():
    base = result()
    candidate = copy.deepcopy(base)
    candidate['version'] = '1.3.6'
    candidate['timings_ns'] = {'0': [5, 10], '2': [15, 20]}
    assert bench.compare(base, candidate)['median_paired_query_ratio'] == 2
    candidate['results']['2'] = bench.validate_hits([(1, 1.)], 3)
    assert bench.compare(base, candidate)['mismatched_positions'] == [2]


@pytest.mark.parametrize('key,value', [
    ('corpus_sha256', 'changed'), ('rows', 4), ('failed_indices', [1]),
    ('positions', [2, 0]), ('threshold', .9), ('fingerprint', 'ecfp4'),
    ('seed', 43), ('threads', {}), ('python', 'different'), ('platform', 'different'),
])
def test_compare_rejects_incompatible_workloads(key, value):
    base = result()
    candidate = copy.deepcopy(base)
    candidate[key] = value
    with pytest.raises(ValueError):
        bench.compare(base, candidate)


def test_compare_rejects_missing_or_bad_timing():
    base = result()
    candidate = copy.deepcopy(base)
    del candidate['results']['0']
    with pytest.raises(ValueError):
        bench.compare(base, candidate)
    candidate = copy.deepcopy(base)
    candidate['timings_ns']['0'] = [0, 1]
    with pytest.raises(ValueError):
        bench.compare(base, candidate)


def test_write_new_never_overwrites_or_aliases_input(tmp_path):
    source = tmp_path / 'source'
    source.write_text('original')
    link = tmp_path / 'hardlink'
    link.hardlink_to(source)
    with pytest.raises(ValueError):
        bench.write_new(link, {}, (source,))
    output = tmp_path / 'output'
    bench.write_new(output, {'ok': True}, (source,))
    with pytest.raises(FileExistsError):
        bench.write_new(output, {}, (source,))
    assert json.loads(output.read_text()) == {'ok': True}
    assert source.read_text() == 'original'


def test_large_sparse_selection_does_not_materialize_the_corpus():
    positions = bench.select_positions(10_000_000, [0, 100, 9_999_999], 100, 42)
    assert len(set(positions)) == 100
    assert not set(positions) & {0, 100, 9_999_999}
    assert all(0 <= p < 10_000_000 for p in positions)
    with pytest.raises(ValueError):
        bench.select_positions(3, [1, 1], 1, 42)


def test_selection_maps_all_valid_ranks_with_consecutive_rejections():
    for rejected in ([0, 1, 2], [2, 3, 4], [0, 2, 4, 6], []):
        positions = bench.select_positions(8, rejected, 8 - len(rejected), 9)
        assert set(positions) == set(range(8)) - set(rejected)


def test_compare_rejects_malformed_result_digests_and_counts():
    base = result()
    for change in ({'count': -1}, {'count': 4}, {'id_set_sha256': 'broken'}, {'ordered_ids_sha256': 'A' * 64}):
        candidate = copy.deepcopy(base)
        candidate['results']['0'].update(change)
        with pytest.raises(ValueError):
            bench.compare(base, candidate)
