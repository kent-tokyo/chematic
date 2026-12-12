import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / 'run_million_morgan_paired.py'
spec = importlib.util.spec_from_file_location('paired_morgan_identity', PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_matching_corpus_identity_is_required_for_every_worker():
    expected = mod.check_corpus_identity({'input_sha256': 'a'*64, 'rows': 100}, None)
    assert mod.check_corpus_identity({'input_sha256': 'a'*64, 'rows': 100}, expected) == expected
    for record in ({'input_sha256': 'b'*64, 'rows': 100}, {'input_sha256': 'a'*64, 'rows': 99},
                   {'input_sha256': 'a'*63, 'rows': 100}, {'input_sha256': 'a'*64, 'rows': True}):
        with pytest.raises(ValueError):
            mod.check_corpus_identity(record, expected)
