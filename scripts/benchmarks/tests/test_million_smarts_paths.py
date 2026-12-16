import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_million_smarts.py'


@pytest.mark.parametrize('alias', ['corpus', 'patterns', 'hardlink', 'report'])
def test_output_cannot_overwrite_inputs(tmp_path, alias):
    corpus = tmp_path / 'molecules.smi'
    patterns = tmp_path / ('out.tsv.json' if alias == 'report' else 'patterns.txt')
    output = tmp_path / 'out.tsv'
    corpus.write_text('C\n')
    patterns.write_text('[C]\n')
    if alias == 'corpus':
        output = corpus
    elif alias == 'patterns':
        output = patterns
    elif alias == 'hardlink':
        os.link(corpus, output)
    result = subprocess.run([sys.executable, str(SCRIPT), '--engine', 'chematic', '--corpus', str(corpus), '--patterns', str(patterns), '--output', str(output), '--limit', '1'], capture_output=True, text=True)
    assert result.returncode != 0 and 'distinct files' in result.stderr
    assert corpus.read_text() == 'C\n' and patterns.read_text() == '[C]\n'
