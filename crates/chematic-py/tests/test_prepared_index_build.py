"""PreparedFingerprintIndex.from_smiles: thread count and input form do not change the index."""
import pytest

import chematic

ROWS = ["c1ccccc1", "CCO", "not smiles", "Cc1ccccc1", "c1ccc2ccccc2c1", "CC(=O)O"] * 3000


def _snapshot(index):
    return (
        len(index),
        index.failed_indices(),
        [index.get_smiles(i) for i in range(len(index))],
        [index.search_threshold(q, 0.3, 50) for q in ("c1ccccc1O", "CCN", "c1ccncc1")],
    )


@pytest.mark.parametrize("fp", ["ecfp4", "rdkit_ecfp4", "maccs"])
@pytest.mark.parametrize("population_sorted", [True, False])
def test_threads_and_iterables_build_the_same_index(fp, population_sorted):
    serial = chematic.PreparedFingerprintIndex.from_smiles(
        ROWS, fp, population_sorted=population_sorted
    )
    expected = _snapshot(serial)
    assert expected[1] == list(range(2, len(ROWS), 6))
    for threads in (2, 4):
        index = chematic.PreparedFingerprintIndex.from_smiles(
            ROWS, fp, population_sorted=population_sorted, threads=threads
        )
        assert _snapshot(index) == expected
    generated = chematic.PreparedFingerprintIndex.from_smiles(
        (row for row in ROWS), fp, population_sorted=population_sorted
    )
    assert _snapshot(generated) == expected


def test_rejects_bad_input_and_thread_counts():
    with pytest.raises(TypeError):
        chematic.PreparedFingerprintIndex.from_smiles("CCO")
    with pytest.raises(TypeError):
        chematic.PreparedFingerprintIndex.from_smiles(["CCO", 1])
    for threads in (0, 65):
        with pytest.raises(ValueError):
            chematic.PreparedFingerprintIndex.from_smiles(["CCO"], threads=threads)
