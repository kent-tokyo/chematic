import copy
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]

def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f'{name}.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

runner = load('mcs_rdkit_options_differential')
collector = load('mcs_rdkit_options_collect')


def ref(smarts='[#6]', atoms=1, bonds=0, canceled=False):
    return SimpleNamespace(smartsString=smarts, numAtoms=atoms, numBonds=bonds, canceled=canceled)


def fake_compare(monkeypatch, smiles, config, result, smarts, timed_out=False):
    monkeypatch.setattr(runner, 'run_rdkit', lambda *args: (result, .1))
    monkeypatch.setattr(runner, 'run_chematic', lambda *args: (smarts, timed_out, .1))
    return runner.compare(smiles, config, 2)


def test_only_strict_fusion_may_lower_reference_match_requirement(monkeypatch):
    pair = ['CC', 'NN']
    plain = fake_compare(monkeypatch, pair, {}, ref(), '[#6]')
    strict = fake_compare(monkeypatch, pair, {'ring_compare': 'strict'}, ref(), '[#6]')
    assert plain['status'] == 'error' and plain['error_stage'] == 'reference'
    assert strict['inputs_needed'] == 1 and strict['status'] == 'match'


def test_invalid_chemical_query_never_matches_zero_counts(monkeypatch):
    result = fake_compare(monkeypatch, ['C', 'N'], {}, ref('', 0, 0), '[')
    assert result['status'] == 'mismatch'
    assert 'invalid SMARTS' in result['error']
    empty = fake_compare(monkeypatch, ['C', 'N'], {}, ref('', 0, 0), '')
    assert empty['status'] == 'match'


def test_invalid_reference_evidence_is_recorded_as_reference_error(monkeypatch):
    for reference in [ref('[', 1, 0), ref('', 1, 0), ref('[#6]', 2, 0), ref('[#8]', 1, 0)]:
        result = fake_compare(monkeypatch, ['C', 'N'], {}, reference, '[#6]')
        assert result['status'] == 'error'
        assert result['error_stage'] == 'reference'


def test_seed_unavailable_is_not_treated_as_unseeded_comparison(monkeypatch):
    monkeypatch.setattr(runner, 'run_rdkit', lambda *args: pytest.fail('reference should not run'))
    result = runner.compare(['C', 'N'], {'seed': True}, 1)
    assert result['status'] == 'unavailable'
    assert result['seed_requested'] is True
    assert result['seed_smarts'] is None


def test_chemical_response_type_and_reference_failures_are_explicit(monkeypatch):
    result = fake_compare(monkeypatch, ['C', 'C'], {}, ref(), None)
    assert result['status'] == 'error' and result['error_stage'] == 'chematic'
    result = fake_compare(monkeypatch, ['C', 'C'], {}, ref(), '[#6]', timed_out='false')
    assert result['status'] == 'error' and result['error_stage'] == 'chematic'
    monkeypatch.setattr(runner, 'run_rdkit', lambda *args: (_ for _ in ()).throw(RuntimeError('oracle failed')))
    result = runner.compare(['C', 'C'], {}, 1)
    assert result['status'] == 'error' and result['error_stage'] == 'reference'


def test_canceled_results_and_fractional_timeout_are_not_silently_promoted(monkeypatch):
    actual_run_rdkit = runner.run_rdkit
    result = fake_compare(monkeypatch, ['C', 'N'], {}, ref('', 0, 0, canceled=True), '')
    assert result['status'] == 'timeout'
    captured = {}
    def find(*args, **kwargs):
        captured.update(kwargs)
        return ref()
    monkeypatch.setattr(runner.rdFMCS, 'FindMCS', find)
    actual_run_rdkit([], {}, None, 1.2)
    assert captured['timeout'] == 2


@pytest.mark.parametrize('verdict,expected', [(True, 'rdkit_smaller'), (False, 'mismatch'), (None, 'unverified')])
def test_larger_result_is_only_accepted_when_verification_is_conclusive(monkeypatch, verdict, expected):
    monkeypatch.setattr(runner, 'verified_larger', lambda *args: verdict)
    result = fake_compare(monkeypatch, ['CC', 'CC'], {}, ref(), '[#6]-[#6]')
    assert result['status'] == expected


def test_unsupported_and_capped_verification_are_inconclusive(monkeypatch):
    query = runner.Chem.MolFromSmarts('[#6]')
    assert runner.verified_larger([object(), object(), object()], query, {}, None) is None
    assert runner.verified_larger([object(), object()], query, {'ring_matches_ring_only': True}, None) is None
    pattern = object()
    monkeypatch.setattr(runner.Chem, 'MolFromSmarts', lambda _: pattern)
    class Molecule:
        def __init__(self, count): self.count = count
        def GetNumBonds(self): return 1
        def GetSubstructMatches(self, target, **kwargs):
            return ((1,),) if target is pattern else ((0,),) * self.count
    assert runner.verified_larger([Molecule(2001), Molecule(1)], query, {}, 'seed') is None
    assert runner.verified_larger([Molecule(2), Molecule(1)], query, {}, 'seed') is False


def test_verifier_exception_is_reported_as_unverified(monkeypatch):
    def fail(*args): raise RuntimeError('verification failed')
    monkeypatch.setattr(runner, 'verified_larger', fail)
    result = fake_compare(monkeypatch, ['CC', 'CC'], {}, ref(), '[#6]-[#6]')
    assert result['status'] == 'unverified'
    assert 'verification failed' in result['verification_error']


@pytest.mark.parametrize('n,t', [(1, .5), (2, 0), (2, 1.1), (2, float('nan'))])
def test_invalid_threshold_inputs(n, t):
    with pytest.raises(ValueError): runner.needed_inputs(n, t)


def chunk(start=0, end=2):
    return {'corpus': 'input.smi', 'corpus_sha256': 'a' * 64, 'chematic': '1', 'rdkit': '2', 'timeout_s': 10,
            'reference_timeout_s': 0, 'max_search_nodes': 'default', 'pair_step': 10,
            'group_step': 40, 'group_size': 4, 'rows_range': [start, end], 'comparisons': 1,
            'runs': 1, 'rows': [{'row': start, 'config': {}, 'seed_smarts': None, 'status': 'match'}]}


def test_collector_accepts_ordered_chunks_and_discloses_gaps():
    assert collector.validate_parts('set', [chunk(0, 2), chunk(2, 4)]) == []
    assert collector.validate_parts('set', [chunk(0, 2), chunk(3, 4)]) == [[2, 3]]


@pytest.mark.parametrize('key,value', [
    ('corpus_sha256', 'b' * 64), ('chematic', 'different'), ('rdkit', 'other'),
    ('timeout_s', 11), ('reference_timeout_s', 12), ('max_search_nodes', 'none'),
    ('pair_step', 9), ('group_step', 9), ('group_size', 3),
])
def test_collector_rejects_mixed_conditions(key, value):
    other = chunk(2, 4); other[key] = value
    with pytest.raises(ValueError): collector.validate_parts('set', [chunk(), other])


@pytest.mark.parametrize('change', [
    lambda p: p.update(rows_range=[1, 1]),
    lambda p: p.update(rows_range=[True, 2]),
    lambda p: p['rows'][0].update(row=4),
    lambda p: p['rows'][0].update(status='unknown'),
    lambda p: p.update(comparisons=2),
    lambda p: p.update(runs=2),
    lambda p: p['rows'].append(copy.deepcopy(p['rows'][0])),
])
def test_collector_rejects_malformed_chunks(change):
    p = chunk(); change(p)
    with pytest.raises(ValueError): collector.validate_parts('set', [p])


def test_collector_rejects_overlaps_and_invalid_names():
    with pytest.raises(ValueError): collector.validate_parts('set', [chunk(0, 3), chunk(2, 4)])
    with pytest.raises(ValueError): collector.validate_parts('../bad', [chunk()])
    with pytest.raises(ValueError): collector.validate_parts('set', [])


@pytest.mark.parametrize('extra', [
    ['--start', '-1', '--stop', '2'], ['--start', '1', '--stop', '1'],
    ['--start', '0', '--stop', '2', '--timeout-s', 'nan'],
    ['--start', '0', '--stop', '2', '--timeout-s', '0'],
    ['--start', '0', '--stop', '2', '--pair-step', '0'],
    ['--start', '0', '--stop', '2', '--group-size', '1'],
    ['--start', '0', '--stop', '2', '--max-search-nodes', '0'],
    ['--start', '0', '--stop', '3'],
])
def test_invalid_runner_cli_fails_before_writing(tmp_path, extra):
    corpus = tmp_path / 'corpus.smi'; corpus.write_text('C\nN\n')
    output = tmp_path / 'result.json'
    command = [sys.executable, str(ROOT / 'mcs_rdkit_options_differential.py'), '--corpus', str(corpus), '--output', str(output), *extra]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode != 0
    assert not output.exists()


def test_runner_rejects_output_alias_of_corpus(tmp_path):
    corpus = tmp_path / 'corpus.smi'; corpus.write_text('C\nN\n')
    alias = tmp_path / 'alias'; alias.hardlink_to(corpus)
    command = [sys.executable, str(ROOT / 'mcs_rdkit_options_differential.py'), '--corpus', str(corpus), '--output', str(alias), '--start', '0', '--stop', '2']
    assert subprocess.run(command, capture_output=True).returncode != 0
    assert corpus.read_text() == 'C\nN\n'


def test_runner_records_exclusions_and_fails_when_nothing_is_compared(tmp_path):
    corpus = tmp_path / 'invalid.smi'; corpus.write_text('invalid[[\ninvalid[[\n')
    output = tmp_path / 'result.json'
    command = [sys.executable, str(ROOT / 'mcs_rdkit_options_differential.py'), '--corpus', str(corpus), '--output', str(output), '--start', '0', '--stop', '2']
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode != 0
    report = json.loads(output.read_text())
    assert report['comparisons'] == 0
    assert report['definitive_results'] == 0
    assert report['excluded_blocks'][0]['row'] == 0


def test_collector_rejects_bad_provenance_and_exclusion_metadata():
    for update in [{'corpus_sha256': 'bad'}, {'chematic': ''}, {'timeout_s': True}, {'excluded_blocks': None}]:
        part = chunk(); part.update(update)
        with pytest.raises(ValueError): collector.validate_parts('set', [part])


def test_collector_empty_artifact_set_fails(tmp_path):
    command = [sys.executable, str(ROOT / 'mcs_rdkit_options_collect.py'), str(tmp_path), str(tmp_path / 'out')]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode != 0
    assert not (tmp_path / 'out' / 'results' / 'summary.json').exists()
