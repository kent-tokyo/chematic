import json
from pathlib import Path

import numpy as np
import pytest
import chematic

FIXTURES = Path(__file__).resolve().parents[2] / 'chematic-trajectory' / 'tests' / 'fixtures'


@pytest.mark.parametrize('name', [
    'chemfiles-4d-dynamic.dcd',
    'chemfiles-4d-dynamic-64-le.dcd',
    'chemfiles-4d-dynamic-64-be.dcd',
])
def test_four_dimensional_dcd_stream(name):
    reference = json.loads((FIXTURES / 'chemfiles-4d-dynamic.json').read_text(encoding="utf-8"))
    frames = list(chematic.DcdFourDimensionalReader(FIXTURES / name))
    assert len(frames) == 5
    for i, frame in enumerate(frames):
        np.testing.assert_array_equal(frame['positions'], reference['positions'][i])
        np.testing.assert_array_equal(frame['fourth'], reference['fourth'][i])
        assert frame['fourth'].shape == (27,)
    with chematic.DcdFourDimensionalReader(FIXTURES / name) as reader:
        assert next(reader)['fourth'].shape == (27,)
    assert list(reader) == []


def test_four_dimensional_dcd_errors(tmp_path):
    with pytest.raises(ValueError, match='missing fourth coordinate flag'):
        chematic.DcdFourDimensionalReader(FIXTURES / 'chemfiles-fixed-atoms.dcd')
    with pytest.raises(ValueError, match='dcd_cell_angles'):
        chematic.DcdFourDimensionalReader(FIXTURES / 'chemfiles-4d-dynamic.dcd', dcd_cell_angles='bad')
    bad = tmp_path / 'truncated.dcd'
    bad.write_bytes((FIXTURES / 'chemfiles-4d-dynamic.dcd').read_bytes()[:-1])
    with pytest.raises(ValueError, match='Truncated'):
        list(chematic.DcdFourDimensionalReader(bad))
