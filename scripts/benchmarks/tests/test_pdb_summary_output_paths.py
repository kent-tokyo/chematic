"""Protect shard evidence and both output files from accidental overwrite."""
import os
from pathlib import Path
import subprocess
import sys
import json

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'summarize_3d_pdb_recent.py'


@pytest.mark.parametrize('alias', ['input', 'hardlink', 'outputs'])
def test_rejects_output_alias_before_reading(tmp_path, alias):
    source, json_out, markdown = (tmp_path / s for s in ('shard.json', 'summary.json', 'summary.md'))
    source.write_text('original')
    if alias == 'input':
        json_out = source
    elif alias == 'hardlink':
        os.link(source, markdown)
    else:
        markdown = json_out
    run = subprocess.run([sys.executable, str(SCRIPT), str(source), '--json', str(json_out), '--markdown', str(markdown)], capture_output=True, text=True)
    assert run.returncode != 0
    assert 'outputs must be distinct' in run.stderr
    assert source.read_text() == 'original'


@pytest.mark.parametrize('alias', ['same', 'hardlink', 'symlink'])
def test_duplicate_input_shards_are_rejected(tmp_path, alias):
    source = tmp_path / 'shard.json'
    source.write_text('original')
    other = tmp_path / 'other.json'
    if alias == 'same':
        other = source
    elif alias == 'hardlink':
        os.link(source, other)
    else:
        other.symlink_to(source)
    run = subprocess.run([sys.executable, str(SCRIPT), str(source), str(other),
                          '--json', str(tmp_path / 'summary.json'),
                          '--markdown', str(tmp_path / 'summary.md')], capture_output=True, text=True)
    assert run.returncode != 0 and 'shards must be distinct' in run.stderr
    assert source.read_text() == 'original'


@pytest.mark.parametrize('data', [
    {'confs': 0, 'seed': 42, 'rows': []},
    {'confs': True, 'seed': 42, 'rows': []},
    {'confs': 10, 'seed': True, 'rows': []},
    {'confs': 10, 'seed': 42, 'rows': None},
    {'confs': 10, 'seed': 42, 'rows': [{'name': '', 'arms': {'x': {'outcome': 'ok'}}}]},
    {'confs': 10, 'seed': 42, 'rows': [{'name': 'x', 'arms': {}}]},
    {'confs': 10, 'seed': 42, 'rows': [{'name': 'x', 'arms': {'a': {'outcome': None}}}]},
    {'confs': 10, 'seed': 42, 'rows': [{'name': 'x', 'arms': {'a': {'outcome': 'ok', 'rms': float('nan')}}}]},
    {'confs': 10, 'seed': 42, 'rows': [{'name': 'x', 'arms': {'a': {'outcome': 'ok'}}},
                                       {'name': 'y', 'arms': {'b': {'outcome': 'ok'}}}]},
])
def test_malformed_shards_do_not_write_summary(tmp_path, data):
    source = tmp_path / 'shard.json'
    source.write_text(json.dumps(data))
    output = tmp_path / 'summary.json'
    run = subprocess.run([sys.executable, str(SCRIPT), str(source), '--json', str(output),
                          '--markdown', str(tmp_path / 'summary.md')], capture_output=True, text=True)
    assert run.returncode != 0
    assert not output.exists()
