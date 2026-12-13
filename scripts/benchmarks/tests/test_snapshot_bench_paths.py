"""Benchmark output must never replace input data or its index."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_python_index_snapshot.py'


@pytest.mark.parametrize('alias', ['input-output', 'input-snapshot', 'snapshot-output', 'hardlink'])
def test_rejects_aliased_paths_without_writing(tmp_path, alias):
    source = tmp_path / 'molecules.smi'
    source.write_text('C\nCC\n')
    snapshot = tmp_path / 'index.bin'
    output = tmp_path / 'result.json'
    if alias == 'input-output':
        output = source
    elif alias == 'input-snapshot':
        snapshot = source
    elif alias == 'snapshot-output':
        output = snapshot
    else:
        os.link(source, output)
    run = subprocess.run([sys.executable, str(SCRIPT), '--phase', 'build', '--input', str(source),
                          '--snapshot', str(snapshot), '--output', str(output), '--queries', '1'],
                         text=True, capture_output=True)
    assert run.returncode != 0
    assert 'different files' in run.stderr
    assert source.read_text() == 'C\nCC\n'
    assert not snapshot.exists() or snapshot == source


def test_bounded_input_sampling_and_full_hash(tmp_path):
    import hashlib
    import importlib.util

    spec = importlib.util.spec_from_file_location('snapshot_bench', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    source = tmp_path / 'mixed.smi'
    raw = b' C label\r\n\rCC bad-name-\xff\rN\nO\n'
    source.write_bytes(raw)
    rows, digest = module.read_input_sample(source, 2)
    assert rows == ['C', 'CC']
    assert digest == hashlib.sha256(raw).hexdigest()


def test_query_timing_summary_and_refusals():
    import importlib.util
    spec = importlib.util.spec_from_file_location('snapshot_bench', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.summarize_query_timings([None, 4.0, 1.0, 2.0]) == {'samples': 3, 'median_ms': 2.0, 'p95_ms': 4.0}
    assert module.summarize_query_timings([None]) == {'samples': 0, 'median_ms': None, 'p95_ms': None}


def test_build_and_reload_record_query_timings(tmp_path):
    import json
    corpus, snapshot = tmp_path / 'source.smi', tmp_path / 'snapshot.cidx'
    corpus.write_text('C\ninvalid[[\nCCO\n')
    results = []
    for phase in ('build', 'load'):
        output = tmp_path / (phase + '.json')
        subprocess.run([sys.executable, str(SCRIPT), '--phase', phase, '--input', str(corpus), '--snapshot', str(snapshot), '--output', str(output), '--queries', '3'], check=True, capture_output=True, text=True)
        results.append(json.loads(output.read_text()))
    assert results[0]['results'] == results[1]['results']
    for result in results:
        assert result['query_samples_ms'][1] is None
        assert result['query_ms']['samples'] == 2
        assert result['query_ms']['p95_ms'] >= 0
