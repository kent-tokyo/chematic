"""MaxMin first pick and the parallel Butina neighbour lists."""

import pytest

import chematic

SMILES = ["CCO", "bad(", "CCCO", "c1ccccc1", "c1ccncc1", "CC(=O)O", "CCCCCCCC"]


def test_first_pick_is_the_given_index():
    default = chematic.maxmin_picks(SMILES, 3)
    assert chematic.maxmin_picks(SMILES, 3, first=default[0]) == default
    assert chematic.maxmin_picks(SMILES, 3, first=3)[0] == 3


def test_first_pick_must_be_a_readable_row():
    for index in (1, len(SMILES)):
        with pytest.raises(ValueError):
            chematic.maxmin_picks(SMILES, 3, first=index)


def test_butina_keeps_original_indices():
    clusters = chematic.butina_cluster(SMILES, 0.3)
    assert sorted(i for cluster in clusters for i in cluster) == [0, 2, 3, 4, 5, 6]
