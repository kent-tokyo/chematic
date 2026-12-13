import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location('wheel_agreement', Path(__file__).parents[1] / 'check_published_wheel_agreement.py')
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def record():
    result = {key: key for key in mod.CONDITIONS}
    result['threshold'] = 0.7
    result.update(corpus_sha256='a' * 64, wheel_sha256='b' * 64,
                  native_sha256='c' * 64, index_rows=2)
    result.update(schema='chematic-published-wheel-comparison/1', rows=2, cpu_count=8, patterns=['C', 'N'], query_rows=[0], version='1.0', failed_indices=[], parse_failed_indices=[], smarts_decisions=[[0], []], search_results=[[[0, 1.0]]])
    return result


def test_identical_results_and_different_versions():
    left = record()
    right = record()
    right['version'] = '2.0'
    result, code = mod.compare(left, right)
    assert code == 0 and result['identical']


def test_condition_mismatch_and_missing_data_fail_closed():
    left = record()
    right = record()
    right['threshold'] = 0.5
    assert mod.compare(left, right)[1] == 2
    right = record()
    del right['search_results']
    assert mod.compare(left, right)[1] == 2
    right = record()
    del right['python']
    assert mod.compare(left, right)[1] == 2


def test_decision_or_search_change_reports_record_index():
    left = record()
    right = record()
    right['smarts_decisions'][1] = [1]
    right['search_results'][0] = [[1, 1.0]]
    result, code = mod.compare(left, right)
    assert code == 1
    assert result['differences']['smarts_decisions']['different_indices'] == [1]
    assert result['differences']['search_results']['different_indices'] == [0]


def test_incomplete_results_cannot_be_counted_as_agreement():
    left = record()
    right = record()
    left['smarts_decisions'] = []
    right['smarts_decisions'] = []
    assert mod.compare(left, right)[1] == 2


def test_query_refusals_are_compared_when_present():
    left, right = record(), record()
    left['query_failed_indices'] = [0]
    left['parse_failed_indices'] = [0]
    left['smarts_decisions'][0] = None
    left['search_results'] = [None]
    assert mod.compare(left, right)[1] == 2
    right['query_failed_indices'] = []
    assert mod.compare(left, right)[1] == 1


def test_empty_or_inconsistent_records_are_rejected():
    import copy
    assert mod.compare([], [])[1] == 2
    for change in ({'rows': 0, 'smarts_decisions': [], 'query_rows': [], 'search_results': []},
                   {'query_rows': [], 'search_results': []},
                   {'query_failed_indices': [0], 'search_results': [None]}):
        bad = record()
        bad.update(change)
        assert mod.compare(bad, copy.deepcopy(bad))[1] == 2


def test_malformed_identical_smarts_evidence_is_not_agreement():
    import copy
    cases = [
        {'parse_failed_indices': [0], 'smarts_decisions': [[0], []]},
        {'parse_failed_indices': [], 'smarts_decisions': [None, []]},
        {'parse_failed_indices': [], 'smarts_decisions': [[99], []]},
        {'parse_failed_indices': [], 'smarts_decisions': [[0, 0], []]},
        {'parse_failed_indices': [2], 'smarts_decisions': [[], []]},
    ]
    for update in cases:
        bad = record()
        bad.update(update)
        assert mod.compare(bad, copy.deepcopy(bad))[1] == 2


def test_malformed_search_evidence_is_rejected():
    import copy
    cases = [
        {'failed_indices': [2]},
        {'failed_indices': [0]},
        {'search_results': [[[0, float('nan')]]]},
        {'search_results': [[[0, -0.1]]]},
        {'search_results': [[[0, 1.0], [0, 1.0]]]},
        {'search_results': [None]},
        {'query_failed_indices': [0]},
        {'query_rows': [2]},
    ]
    for update in cases:
        bad = record()
        bad.update(update)
        assert mod.compare(bad, copy.deepcopy(bad))[1] == 2


def test_unverified_package_or_index_cannot_count_as_agreement():
    import copy
    for change in ({'wheel_sha256': 'bad'}, {'native_sha256': '0' * 63},
                   {'corpus_sha256': 'x' * 64}, {'version': ''},
                   {'index_rows': True}, {'index_rows': 1}):
        bad = record()
        bad.update(change)
        assert mod.compare(bad, copy.deepcopy(bad))[1] == 2


def test_cpu_count_is_required_and_must_match():
    left, right = record(), record()
    right['cpu_count'] = 16
    result, code = mod.compare(left, right)
    assert code == 2 and 'cpu_count' in result['different_conditions']
    left['cpu_count'] = right['cpu_count'] = None
    assert mod.compare(left, right)[1] == 2
    del right['cpu_count']
    assert mod.compare(left, right)[1] == 2


def test_invalid_thresholds_and_search_ranking_cannot_pass():
    import copy
    for update in [
        {'threshold': True}, {'threshold': -0.1}, {'threshold': 1.1},
        {'threshold': float('inf')}, {'rows': True},
        {'search_results': [[[0, 0.6]]]},
        {'search_results': [[[0, 0.8], [1, 0.9]]]},
    ]:
        bad = record()
        bad.update(update)
        assert mod.compare(bad, copy.deepcopy(bad))[1] == 2
