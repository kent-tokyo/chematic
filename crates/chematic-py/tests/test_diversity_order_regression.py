"""Keep selection and cluster ordering when fingerprints are reused."""

import chematic


def test_duplicate_invalid_and_tied_inputs_keep_original_indices():
    smiles = ["C", "invalid", "C", "O", "CC", "O", "N"]
    assert chematic.maxmin_picks(smiles, 0) == []
    assert chematic.maxmin_picks(smiles, 3) == [6, 5, 4]
    assert chematic.maxmin_picks(smiles, 100) == [6, 5, 4, 2, 3, 0]
    assert chematic.butina_cluster(smiles, 0.0) == [[6, 0, 2, 3, 4, 5]]
    assert chematic.butina_cluster(smiles, 0.65) == [[5, 3], [2, 0], [6], [4]]
    assert chematic.butina_cluster(smiles, 1.0) == [[5, 3], [2, 0], [6], [4]]


def test_empty_and_singleton_inputs():
    assert chematic.butina_cluster([], 0.65) == []
    assert chematic.maxmin_picks([], 3) == []
    assert chematic.butina_cluster(["C"], 0.65) == [[0]]
    assert chematic.maxmin_picks(["C"], 10) == [0]
