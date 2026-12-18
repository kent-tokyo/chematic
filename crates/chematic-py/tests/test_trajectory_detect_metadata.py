import pytest
import chematic


def test_format_detection_and_metadata_loss():
    frames = [{'positions': [[0., 0., 0.], [1., 2., 3.]], 'step': 3, 'time_ps': 1.5}]
    assert chematic.trajectory_metadata_losses(frames, 'dcd') == [(0, 'step'), (0, 'time_ps')]
    assert chematic.trajectory_metadata_losses(frames, 'xtc') == []
    with pytest.raises(ValueError, match='metadata'):
        chematic.write_trajectory(frames, 'dcd', require_metadata=True)
    payload = chematic.write_trajectory(frames, 'dcd')
    decoded = chematic.read_trajectory(payload, 'auto')
    assert len(decoded) == 1
    assert decoded[0]['positions'] == frames[0]['positions']
    assert decoded[0]['step'] is None
    with pytest.raises(ValueError, match='unrecognized'):
        chematic.read_trajectory(b'garbage!', 'auto')
