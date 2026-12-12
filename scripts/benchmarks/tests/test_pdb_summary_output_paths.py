"""Protect shard evidence and both output files from accidental overwrite."""
import os
from pathlib import Path
import subprocess
import sys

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
