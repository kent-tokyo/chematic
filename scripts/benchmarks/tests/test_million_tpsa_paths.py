import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_million_tpsa.py'


@pytest.mark.parametrize('alias', ['same', 'hardlink', 'report'])
def test_benchmark_does_not_overwrite_corpus(tmp_path, alias):
    corpus = tmp_path / ('out.tsv.json' if alias == 'report' else 'input.smi')
    output = tmp_path / 'out.tsv'
    corpus.write_text('CC\n')
    if alias == 'same':
        output = corpus
    elif alias == 'hardlink':
        os.link(corpus, output)
    run = subprocess.run([sys.executable, str(SCRIPT), '--engine', 'chematic', '--corpus', str(corpus), '--output', str(output), '--limit', '1'], capture_output=True, text=True)
    assert run.returncode != 0 and 'distinct files' in run.stderr
    assert corpus.read_text() == 'CC\n'
