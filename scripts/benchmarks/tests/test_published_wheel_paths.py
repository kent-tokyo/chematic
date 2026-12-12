import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'compare_published_wheels.py'


@pytest.mark.parametrize('alias', ['corpus', 'wheel', 'hardlink', 'symlink'])
def test_output_alias_is_rejected_before_opening_data(tmp_path, alias):
    corpus, wheel, output = (tmp_path / name for name in ('corpus.smi', 'wheel.whl', 'results.json'))
    corpus.write_bytes(b'C\n')
    wheel.write_bytes(b'wheel')
    if alias == 'corpus':
        output = corpus
    elif alias == 'wheel':
        output = wheel
    elif alias == 'hardlink':
        os.link(corpus, output)
    else:
        output.symlink_to(wheel)
    result = subprocess.run([sys.executable, str(SCRIPT), '--corpus', str(corpus), '--wheel', str(wheel), '--output', str(output)], capture_output=True, text=True)
    assert result.returncode != 0
    assert 'output must not refer' in result.stderr
    assert corpus.read_bytes() == b'C\n'
    assert wheel.read_bytes() == b'wheel'
