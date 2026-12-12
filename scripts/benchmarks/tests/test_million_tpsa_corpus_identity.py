import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / 'run_million_tpsa_paired.py'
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
