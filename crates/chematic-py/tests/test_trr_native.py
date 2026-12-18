from pathlib import Path
import pytest
import chematic


def make_frame(precision):
    return {'positions': [[1.0, 2.0, 3.0]], 'velocities': [[0.25, 0.5, 0.75]],
            'forces': [[4.0, 5.0, 6.0]], 'cell': [[10.0, 0.0, 0.0], [0.0, 11.0, 0.0], [0.0, 0.0, 12.0]],
            'virial': [[1.25]*3]*3, 'pressure': [[2.5]*3]*3, 'step': 42,
            'time_ps': 3.5, 'lambda': 0.625, 'precision': precision}


def test_mixed_precision_and_trr_fields_roundtrip():
    frames = [make_frame('single'), make_frame('double')]
    frames[1]['positions'] = None
    frames[1]['virial'] = None
    frames[1]['lambda'] = 0.125
    actual = chematic.read_trr_native(chematic.write_trr_native(frames))
    assert [f['precision'] for f in actual] == ['single', 'double']
    for source, frame in zip(frames, actual):
        for key in ('positions', 'velocities', 'forces', 'cell', 'virial', 'pressure'):
            if source[key] is None:
                assert frame[key] is None
            else:
                for expected, got in zip(source[key], frame[key]):
                    assert got == pytest.approx(expected, abs=1e-6)
        for key in ('step', 'time_ps', 'lambda'):
            assert frame[key] == source[key]


def test_real_trr_and_rejections():
    path = Path(__file__).resolve().parents[2] / 'chematic-trajectory/tests/fixtures/mda-3frames.trr'
    data = path.read_bytes()
    frames = chematic.read_trr_native(data)
    assert len(frames) == 3
    assert all(f['precision'] == 'single' for f in frames)
    common = chematic.read_trajectory(data, 'trr')
    assert frames[0]['positions'][0] == pytest.approx(common[0]['positions'][0])
    with pytest.raises(ValueError):
        chematic.read_trr_native(data[:-1])
    with pytest.raises(ValueError, match='precision'):
        chematic.write_trr_native([{**make_frame('single'), 'precision': 'unknown'}])
    with pytest.raises(ValueError, match='lambda'):
        frame = make_frame('single'); del frame['lambda']
        chematic.write_trr_native([frame])
    with pytest.raises(ValueError):
        chematic.write_trr_native([])
    with pytest.raises(ValueError, match='unknown field.*pressure_extra'):
        chematic.write_trr_native([{**make_frame('single'), 'pressure_extra': 1}])
    with pytest.raises(ValueError, match='frame keys must be strings'):
        chematic.write_trr_native([{**make_frame('single'), 1: 'unexpected'}])
