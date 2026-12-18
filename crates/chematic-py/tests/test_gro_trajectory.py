import copy

import chematic
import pytest


def frame(title, x):
    return (f'{title}\n2\n'
            f'{1:5}{"SOL":<5}{"OW":>5}{1:5}{x:8.3f}{0.2:8.3f}{0.3:8.3f}{0.1:8.4f}{-0.2:8.4f}{0.3:8.4f}\n'
            f'{1:5}{"SOL":<5}{"HW1":>5}{2:5}{0.4:8.3f}{0.5:8.3f}{0.6:8.3f}{0.4:8.4f}{-0.5:8.4f}{0.6:8.4f}\n'
            '2.0 2.2 3.0 0.1 0.0 0.0 0.2 0.0 0.0\n')


def test_multiframe_roundtrip_keeps_titles_geometry_and_units():
    first, second = frame('first', 0.1), frame('second', 0.2)
    records = chematic.read_gro_trajectory(first + second)
    assert len(records) == 2
    assert records[0]['source_text'] == first
    assert records[1]['source_text'] == second
    assert records[0]['frame']['positions'][0] == pytest.approx([1, 2, 3])
    assert records[0]['frame']['velocities'][0] == pytest.approx([1, -2, 3])
    assert records[0]['frame']['cell'][0] == pytest.approx([20, 1, 0])
    records[1]['frame']['positions'][0][0] = -1.25
    out = chematic.read_gro_trajectory(chematic.write_gro_trajectory(records))
    assert out[1]['source_text'].startswith('second\n')
    assert out[1]['frame']['positions'][0][0] == pytest.approx(-1.25)
    assert out[1]['frame']['velocities'][0] == pytest.approx([1, -2, 3])
    assert out[1]['frame']['cell'][0] == pytest.approx([20, 1, 0])


def test_writer_refuses_unrepresentable_or_unknown_fields():
    original = chematic.read_gro_trajectory(frame('first', 0.1))
    for key, value in [('forces', [[0, 0, 0]] * 2), ('step', 1), ('time_ps', 1.0)]:
        records = copy.deepcopy(original)
        records[0]['frame'][key] = value
        with pytest.raises(ValueError, match='not encoded'):
            chematic.write_gro_trajectory(records)
    records = copy.deepcopy(original)
    records[0]['frame']['unrecognized'] = 1
    with pytest.raises(ValueError, match='unknown field'):
        chematic.write_gro_trajectory(records)
    records = copy.deepcopy(original)
    records[0]['unexpected'] = 1
    with pytest.raises(ValueError, match='unknown field'):
        chematic.write_gro_trajectory(records)
    with pytest.raises(ValueError):
        chematic.write_gro_trajectory(original, precision=0)
    with pytest.raises(ValueError):
        chematic.write_gro_trajectory([])


def test_reader_and_writer_reject_changed_atom_identity():
    first = frame('first', 0.1)
    changed = frame('second', 0.2).replace('  HW1', '  HW2')
    with pytest.raises(ValueError, match='IdentityChanged'):
        chematic.read_gro_trajectory(first + changed)
    records = chematic.read_gro_trajectory(first + frame('second', 0.2))
    records[1]['source_text'] = changed
    with pytest.raises(ValueError, match='IdentityChanged'):
        chematic.write_gro_trajectory(records)
