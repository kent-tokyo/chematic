"""Integer and text guards keep Python's bool and subtype semantics."""

import chematic
import pytest


class IntSubclass(int):
    pass


def test_integer_subclasses_are_accepted_but_bool_is_rejected():
    result = chematic.write_gzmat(
        ['He'], [[0.0, 0.0, 0.0]], [[]],
        charge=IntSubclass(0), multiplicity=IntSubclass(1),
    )
    assert '\n0 1\n' in result
    with pytest.raises(ValueError, match='charge must be an integer, excluding bool'):
        chematic.write_gzmat(['He'], [[0.0, 0.0, 0.0]], [[]], charge=True, multiplicity=1)
    with pytest.raises(ValueError, match='reference indices must be integers, excluding bool'):
        chematic.cartesian_to_zmatrix(['He', 'He'], [[0, 0, 0], [1, 0, 0]], [[], [True]])


@pytest.mark.parametrize('row', ['text', b'text', bytearray(b'text')])
def test_reaction_coordinate_rows_reject_text_and_bytes(row):
    with pytest.raises(TypeError, match='coordinate row must contain numeric pairs'):
        chematic.write_reaction_cdxml_checked('C>>O', [row, [[0, 0]]], [[100, 0], [200, 0]])
