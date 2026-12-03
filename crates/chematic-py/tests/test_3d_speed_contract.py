"""Coordinate extraction and output contracts for 3D descriptor fast paths."""
import pytest
import chematic


@pytest.mark.parametrize('method', ['sasa_per_atom_3d', 'getaway', 'autocorr_3d', 'whim_getaway'])
def test_coordinate_sequence_types(method):
    mol = chematic.from_smiles('CCO')
    floats = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
    expected = getattr(mol, method)(floats)
    assert getattr(mol, method)(tuple(tuple(row) for row in floats)) == expected
    assert getattr(mol, method)([[int(x) for x in row] for row in floats]) == expected

    class Row(list):
        pass

    class Outer(list):
        pass

    assert getattr(mol, method)(Outer(Row(row) for row in floats)) == expected
    with pytest.raises((TypeError, ValueError)):
        getattr(mol, method)([[0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    with pytest.raises(ValueError, match='coordinates must all be finite'):
        getattr(mol, method)([[float('nan'), 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    with pytest.raises(ValueError, match='expected 3 coordinates, got 1'):
        getattr(mol, method)([[0.0, 0.0, 0.0]])
