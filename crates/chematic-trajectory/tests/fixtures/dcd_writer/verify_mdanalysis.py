"""Verify CHEMATIC_DCD_EXPORT outputs with MDAnalysis 2.11.0."""
import sys
import numpy as np
from MDAnalysis.coordinates.DCD import DCDReader

for name in ('true', 'false'):
    with DCDReader(f'{sys.argv[1]}-{name}.dcd') as reader:
        assert len(reader) == 2
        np.testing.assert_allclose(reader.dt, 1., atol=1e-6)
        for ts in reader:
            np.testing.assert_allclose(ts.positions, [[1, 2, 3], [4, 5, 6]], atol=1e-6)
            if name == 'true':
                np.testing.assert_allclose(ts.dimensions, [10, 11, 12, 60, 80, 100], atol=1e-5)
            else:
                assert ts.dimensions is None
