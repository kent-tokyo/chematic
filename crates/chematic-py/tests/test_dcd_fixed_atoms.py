"""Verify fixed-atom files through the installed Python trajectory APIs."""
import json
from pathlib import Path

import numpy as np
import pytest
import chematic


@pytest.mark.skipif(not hasattr(chematic, 'TrajectoryReader'), reason='trajectory feature not built')
def test_fixed_atom_dcd_buffer_and_indexed_reads():
    root = Path(__file__).resolve().parents[2] / 'chematic-trajectory/tests/fixtures'
    fixture = (root / 'chemfiles-fixed-atoms.json').read_text(encoding='utf-8')
    expected = json.loads(fixture)['positions_angstrom']
    for name in ['chemfiles-fixed-atoms.dcd', 'chemfiles-fixed-atoms-64-le.dcd', 'chemfiles-fixed-atoms-64-be.dcd']:
        path = root / name
        buffered = chematic.read_trajectory(path.read_bytes(), 'auto')
        indexed = chematic.TrajectoryReader(str(path))
        assert len(indexed) == len(buffered) == 10
        sequential = list(chematic.TrajectoryReader(str(path)))
        for index in [9, 0, 1, 7]:
            np.testing.assert_allclose(buffered[index]['positions'], expected[index], atol=1e-7, rtol=0)
            np.testing.assert_allclose(indexed[index]['positions'], expected[index], atol=1e-7, rtol=0)
            np.testing.assert_allclose(sequential[index]['positions'], expected[index], atol=1e-7, rtol=0)
