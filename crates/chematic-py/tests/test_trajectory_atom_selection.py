import pytest
import chematic


def test_order_metadata_and_invalid_frames():
    selection = chematic.TrajectoryAtomSelection(3, [2, 0])
    assert selection.indices == [2, 0]
    frame = {'positions': [[1., 0., 0.], [2., 0., 0.], [3., 0., 0.]],
             'velocities': [[10., 0., 0.], [20., 0., 0.], [30., 0., 0.]],
             'forces': [[11., 0., 0.], [21., 0., 0.], [31., 0., 0.]],
             'cell': [[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]],
             'time_ps': 2.5, 'step': 7}
    out = selection.project(frame)
    assert out['positions'] == [[3., 0., 0.], [1., 0., 0.]]
    assert out['velocities'] == [[30., 0., 0.], [10., 0., 0.]]
    assert out['forces'] == [[31., 0., 0.], [11., 0., 0.]]
    assert (out['cell'], out['time_ps'], out['step']) == (frame['cell'], 2.5, 7)
    with pytest.raises(ValueError, match='AtomCountMismatch'):
        selection.project({'positions': [[0., 0., 0.]]})
    for indices in ([], [1, 1], [3]):
        with pytest.raises(ValueError):
            chematic.TrajectoryAtomSelection(3, indices)
