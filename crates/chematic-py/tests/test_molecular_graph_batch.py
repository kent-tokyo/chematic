import numpy as np
import pytest
import chematic


def test_graph_batch_no_cross_molecule_edges_and_schema():
    a = chematic.from_smiles('CO')
    b = chematic.from_smiles('N')
    batch = chematic.molecular_graph_batch([a, b])
    assert batch['schema_version'] == 'chematic-graph-v1'
    assert batch['atom_columns'] == ['atomic_number', 'isotope', 'formal_charge', 'aromatic', 'explicit_hydrogens', 'degree']
    np.testing.assert_array_equal(batch['graph_ptr'], [0, 2, 3])
    np.testing.assert_array_equal(batch['atom_features'][:, 0], [6, 8, 7])
    np.testing.assert_array_equal(batch['edge_index'], [[0, 1], [1, 0]])
    np.testing.assert_array_equal(batch['edge_features'], [[1, 0], [1, 0]])
    assert batch['atom_features'].dtype == np.int64
    empty = chematic.molecular_graph_batch([])
    assert empty['atom_features'].shape == (0, 6)
    assert empty['edge_index'].shape == (2, 0)
    np.testing.assert_array_equal(empty['graph_ptr'], [0])


def test_graph_batch_rejects_wrong_type_and_limit():
    with pytest.raises(TypeError):
        chematic.molecular_graph_batch(['CO'])
    with pytest.raises(ValueError):
        chematic.molecular_graph_batch([chematic.from_smiles('C')] * 1025)
