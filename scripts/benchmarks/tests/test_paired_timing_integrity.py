"""Incomplete paired timings cannot support a reported speedup interval."""
import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / 'bench_corpus.py'
spec = importlib.util.spec_from_file_location('paired_timing_integrity', PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_unequal_samples_are_not_silently_truncated():
    with pytest.raises(ValueError, match='equal lengths'):
        mod.paired_median_ratio_ci([1, 2], [1], seed=1)


@pytest.mark.parametrize('bad', [0, -1, float('nan'), float('inf'), None, True])
def test_invalid_pair_makes_interval_unavailable(bad):
    assert mod.paired_median_ratio_ci([2, bad], [1, 1], seed=1) is None


def test_valid_pairs_remain_reproducible():
    result = mod.paired_median_ratio_ci([2, 4], [1, 2], seed=1)
    assert result['median'] == 2 and result['blocks'] == 2 and result['winning_blocks'] == 2
