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
