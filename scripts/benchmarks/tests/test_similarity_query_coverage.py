"""Missing or duplicated queries cannot establish search agreement."""
import copy
import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).with_name('test_compare_pubchem_similarity.py')
spec = importlib.util.spec_from_file_location('similarity_fixture', PATH)
fixture = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixture)


def compare(rows):
    return fixture.ComparePubchemSimilarityTests().run_comparator(rows)


def data():
    return [fixture.observation(arm, [[0, 1.0]]) for arm in ('base', 'candidate', 'fpsim2')]


def test_duplicate_query_is_rejected():
    rows = data()
    for row in rows:
        row['records']['0.7'].append(copy.deepcopy(row['records']['0.7'][0]))
    process, output = compare(rows)
    assert process.returncode != 0 and output is None
    assert 'duplicate query' in process.stderr


def test_missing_top10_is_rejected():
    rows = data()
    for row in rows[:2]:
        row['records']['top10'] = []
    process, output = compare(rows)
    assert process.returncode != 0 and output is None
    assert 'top10 query coverage' in process.stderr
