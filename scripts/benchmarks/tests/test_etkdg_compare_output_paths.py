import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'compare_etkdg_quality_runs.py'


@pytest.mark.parametrize('alias', ['baseline', 'candidate', 'hardlink'])
def test_output_never_overwrites_quality_evidence(tmp_path, alias):
    baseline, candidate, output = (tmp_path / name for name in ('base.json', 'candidate.json', 'out.json'))
    baseline.write_text('base')
    candidate.write_text('candidate')
    if alias == 'baseline':
        output = baseline
    elif alias == 'candidate':
        output = candidate
    else:
        os.link(baseline, output)
    run = subprocess.run([sys.executable, str(SCRIPT), str(baseline), str(candidate), '--output', str(output)], capture_output=True, text=True)
    assert run.returncode != 0 and 'output must be distinct' in run.stderr
    assert baseline.read_text() == 'base'
    assert candidate.read_text() == 'candidate'
