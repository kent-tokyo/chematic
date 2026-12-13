import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'validation' / 'space_group_cod_summary.py'


def run_summary(source, output):
    return subprocess.run([sys.executable, str(SCRIPT), str(source), str(output)], capture_output=True, text=True)


def test_incomplete_reference_is_separate_from_mismatch(tmp_path):
    source, output = tmp_path / 'rows.jsonl', tmp_path / 'summary.json'
    source.write_text('\n'.join(json.dumps(row) for row in [
        {'file': 'one.cif', 'status': 'equal'},
        {'file': 'two.cif', 'status': 'reference-incomplete', 'operations': 0},
        {'file': 'three.cif', 'status': 'explicit-error', 'error': 'bad input'},
    ]))
    result = run_summary(source, output)
    assert result.returncode == 0, result.stderr
    report = json.loads(output.read_text())
    assert report['files'] == 3 and len(report['reference_incomplete']) == 1
    assert report['different'] == []


@pytest.mark.parametrize('content', ['', '{}\n', '{"file":"a", "status":"unknown"}\n',
                                      '{"file":"a", "status":"table-refused"}\n'])
def test_bad_inputs_do_not_publish_success(tmp_path, content):
    source, output = tmp_path / 'rows.jsonl', tmp_path / 'summary.json'
    source.write_text(content)
    assert run_summary(source, output).returncode != 0
    assert not output.exists()


@pytest.mark.parametrize('alias', ['same', 'hardlink', 'symlink'])
def test_output_does_not_overwrite_input(tmp_path, alias):
    source, output = tmp_path / 'rows.jsonl', tmp_path / 'summary.json'
    source.write_text('preserve')
    if alias == 'same':
        output = source
    elif alias == 'hardlink':
        os.link(source, output)
    else:
        output.symlink_to(source)
    result = run_summary(source, output)
    assert result.returncode != 0 and 'distinct' in result.stderr
    assert source.read_text() == 'preserve'
