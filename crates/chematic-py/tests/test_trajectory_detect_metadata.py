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


def test_dcd_charmm_cell_in_bytes_api():
    import struct
    frames = [{'positions': [[0., 0., 0.]], 'cell': [[30., 0., 0.], [0., 31., 0.], [0., 0., 32.]]}]
    data = chematic.write_trajectory(frames, 'dcd')
    marker = struct.pack('<i', 48) + struct.pack('<d', 30.)
    patched = struct.pack('<6d', 30., -2., 31., 3., 4., 32.)
    assert data.count(marker) == 1
    offset = data.index(marker) + 4
    data = data[:offset] + patched + data[offset + 48:]
    with pytest.raises(ValueError):
        chematic.read_trajectory(data, 'dcd')
    for convention in ('auto', 'charmm-matrix'):
        result = chematic.read_trajectory(data, 'dcd', dcd_cell_angles=convention)
        assert result[0]['cell'] == [[30., -2., 3.], [-2., 31., 4.], [3., 4., 32.]]


def test_unambiguous_cell_refuses_real_ambiguous_fixture():
    from pathlib import Path
    path = (Path(__file__).resolve().parents[2] / 'chematic-trajectory/tests/fixtures'
            / 'chemfiles-charmm-matrix.dcd')
    data = path.read_bytes()
    assert chematic.read_trajectory(data, 'dcd', dcd_cell_angles='charmm-matrix')
    with pytest.raises(ValueError, match='ambiguous cell convention'):
        chematic.read_trajectory(data, 'dcd', dcd_cell_angles='unambiguous')
    reader = chematic.TrajectoryReader(path, dcd_cell_angles='unambiguous')
    with pytest.raises(ValueError, match='ambiguous cell convention'):
        list(reader)

    simple = [{'positions': [[0., 0., 0.]], 'cell': [[30., 0., 0.], [0., 31., 0.], [0., 0., 32.]]}]
    unambiguous = chematic.read_trajectory(chematic.write_trajectory(simple, 'dcd'), 'dcd',
                                           dcd_cell_angles='unambiguous')
    assert len(unambiguous) == 1
