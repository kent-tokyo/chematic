import numpy as np
import pytest
import chematic


def test_radius_graph_arrays_and_noncontiguous_input():
    coords = np.array([[2., 0., 0.], [1., 0., 0.], [0., 0., 0.]])[::-1]
    result = chematic.radius_graph(coords, 1.)
    np.testing.assert_array_equal(result['edge_index'], [[0, 1, 1, 2], [1, 0, 2, 1]])
    np.testing.assert_array_equal(result['displacement'], [[1, 0, 0], [-1, 0, 0], [1, 0, 0], [-1, 0, 0]])
    np.testing.assert_array_equal(result['distance'], [1, 1, 1, 1])
    assert result['edge_index'].dtype == np.int64
    empty = chematic.radius_graph(np.zeros((0, 3)), 1.)
    assert empty['edge_index'].shape == (2, 0)
    assert empty['displacement'].shape == (0, 3)


def test_radius_graph_rejects_invalid_and_bounded_work():
    with pytest.raises(ValueError):
        chematic.radius_graph(np.array([[np.nan, 0., 0.]]), 1.)
    with pytest.raises(ValueError):
        chematic.radius_graph(np.zeros((4, 3)), 1., max_edges=2)
    with pytest.raises(ValueError):
        chematic.radius_graph(np.zeros((4, 2)), 1.)
