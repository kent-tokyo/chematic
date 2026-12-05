import math

import pytest

import chematic


def record(value, dimension="2d", version=2, generator=None):
    return chematic.PharmacophoreFingerprintRecord(
        bytes([value]) + bytes(255), dimension, version, generator
    )


def test_index_search_and_ties_match_record_comparison():
    query = record(3)
    values = [record(1), query, record(1, generator="other"), record(0)]
    index = chematic.PharmacophoreFingerprintIndex("2d", 2, values)
    assert (index.dimension, index.layout_version, len(index)) == ("2d", 2, 4)
    assert index.records == tuple(values)
    assert index.search(query, k=10) == [(1, 1.0), (0, 0.5), (2, 0.5), (3, 0.0)]
    assert index.search(query, k=2, threshold=0.5) == [(1, 1.0), (0, 0.5)]
    assert index.search(query, threshold=math.nextafter(0.5, 1)) == [(1, 1.0)]
    assert index.search(query, k=0) == []
    assert index.search(query, k=10**100) == index.search(query, k=10)
    zeros = chematic.PharmacophoreFingerprintIndex("2d", 2, [record(0)])
    assert zeros.search(record(0)) == [(0, 1.0)]


def test_index_rejects_mixed_records_atomically_and_even_for_empty_search():
    good = record(1)
    bad_version = record(1, version=1)
    bad_dimension = record(1, dimension="3d")
    index = chematic.PharmacophoreFingerprintIndex("2d", 2, [good])
    for bad in (bad_version, bad_dimension):
        with pytest.raises(ValueError, match="dimensions and layout versions"):
            index.add(bad)
        with pytest.raises(ValueError, match="dimensions and layout versions"):
            index.extend([good, bad])
        with pytest.raises(ValueError, match="dimensions and layout versions"):
            index.search(bad, k=0)
        assert index.records == (good,)
    with pytest.raises(TypeError):
        index.add(good.bits)
    with pytest.raises(ValueError):
        chematic.PharmacophoreFingerprintIndex("2d", True)
    with pytest.raises(ValueError):
        chematic.PharmacophoreFingerprintIndex("4d", 2)
    for threshold in (-0.1, 1.1, math.nan, math.inf, True, 10**1000):
        with pytest.raises(ValueError, match="threshold"):
            index.search(good, k=0, threshold=threshold)
    for k in (-1, True, 1.5):
        with pytest.raises(ValueError, match="k"):
            index.search(good, k=k)
