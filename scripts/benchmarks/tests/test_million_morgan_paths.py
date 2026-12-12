import os
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_million_morgan.py'


@pytest.mark.parametrize('alias', ['same', 'hardlink', 'report'])
def test_benchmark_will_not_overwrite_corpus(tmp_path, alias):
    corpus = tmp_path / ('result.tsv.json' if alias == 'report' else 'input.smi')
    corpus.write_text('CC\n')
    output = tmp_path / 'result.tsv'
    if alias == 'same':
        output = corpus
    elif alias == 'hardlink':
        os.link(corpus, output)
    result = subprocess.run([sys.executable, str(SCRIPT), '--engine', 'chematic', '--corpus', str(corpus), '--output', str(output), '--limit', '1'], capture_output=True, text=True)
    assert result.returncode != 0 and 'distinct files' in result.stderr
    assert corpus.read_text() == 'CC\n'
