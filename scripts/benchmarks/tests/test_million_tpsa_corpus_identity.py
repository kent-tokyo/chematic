import importlib.util
import hashlib
import sys
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / 'run_million_tpsa_paired.py'
sys.path.insert(0, str(PATH.parent))
spec = importlib.util.spec_from_file_location('paired_tpsa_identity', PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_every_worker_must_read_the_same_corpus():
    good = {'input_sha256': 'a'*64, 'rows': 100}
    expected = mod.check_corpus_identity(good, None)
    assert mod.check_corpus_identity(good, expected) == expected
    for changed in ({'input_sha256': 'b'*64, 'rows': 100}, {'input_sha256': 'a'*64, 'rows': 99},
                    {'input_sha256': 'a'*63, 'rows': 100}, {'input_sha256': 'a'*64, 'rows': True}):
        with pytest.raises(ValueError):
            mod.check_corpus_identity(changed, expected)


@pytest.mark.parametrize('output', ['paired.json', 'chematic.tsv', 'chematic.tsv.json'])
def test_paired_outputs_cannot_alias_input(tmp_path, output):
    corpus = tmp_path / 'corpus.smi'
    corpus.write_text('CC\n')
    (tmp_path / output).hardlink_to(corpus)
    with pytest.raises(ValueError, match='distinct'):
        mod.validate_output_paths(corpus, tmp_path)
    assert corpus.read_text() == 'CC\n'


def test_paired_outputs_cannot_alias_each_other(tmp_path):
    first = tmp_path / 'chematic.tsv'
    first.write_text('existing')
    (tmp_path / 'rdkit.tsv').hardlink_to(first)
    with pytest.raises(ValueError, match='distinct'):
        mod.validate_output_paths(tmp_path / 'corpus.smi', tmp_path)


def test_worker_output_is_verified_against_report(tmp_path):
    output = tmp_path / 'output.tsv'
    data = b'1\t0\n2\t10\n'
    output.write_bytes(data)
    report = {'engine': 'chematic', 'timed_ns': 10, 'rows': 2,
              'output_sha256': hashlib.sha256(data).hexdigest()}
    mod.validate_worker_output(report, output, 'chematic')
    for change in ({'engine': 'rdkit'}, {'timed_ns': True}, {'timed_ns': -1},
                   {'rows': 1}, {'output_sha256': '0' * 64}):
        with pytest.raises(ValueError):
            mod.validate_worker_output({**report, **change}, output, 'chematic')
    output.write_bytes(data + b'3\t20\n')
    with pytest.raises(ValueError, match='report'):
        mod.validate_worker_output(report, output, 'chematic')
