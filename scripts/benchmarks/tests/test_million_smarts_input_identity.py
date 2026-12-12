import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / 'run_million_smarts_paired.py'
spec = importlib.util.spec_from_file_location('paired_smarts_identity', PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_paired_runs_require_matching_corpus_and_patterns():
    good = {'input_sha256': 'a'*64, 'patterns_sha256': 'b'*64, 'rows': 100}
    expected = mod.check_input_identity(good, None)
    assert mod.check_input_identity(good, expected) == expected
    for changed in ({**good, 'input_sha256': 'c'*64}, {**good, 'patterns_sha256': 'c'*64},
                    {**good, 'rows': 99}, {**good, 'patterns_sha256': 'invalid'}, {**good, 'rows': True}):
        with pytest.raises(ValueError):
            mod.check_input_identity(changed, expected)
