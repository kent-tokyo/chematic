import pytest
import chematic


def test_trr_source_losses_are_reported_per_frame():
    frames = [{'positions': [[0., 1., 2.]], 'step': i, 'time_ps': float(i)} for i in range(2)]
    data = chematic.write_trajectory(frames, 'trr', trr_lambda=0.25)
    decoded, losses = chematic.read_trajectory_with_source_losses(data, 'auto')
    assert len(decoded) == 2
    assert decoded[0]['positions'][0] == pytest.approx([0., 1., 2.])
    assert losses == [(0, 'lambda'), (1, 'lambda')]
    with pytest.raises(ValueError):
        chematic.read_trajectory_with_source_losses(data[:-1], 'trr')
