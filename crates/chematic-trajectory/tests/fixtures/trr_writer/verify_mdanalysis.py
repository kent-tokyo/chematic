"""Verify CHEMATIC_TRR_EXPORT outputs with MDAnalysis 2.11.0."""
import sys
import numpy as np
from MDAnalysis.coordinates.TRR import TRRReader

for precision in ('single', 'double'):
    with TRRReader(f'{sys.argv[1]}-{precision}.trr') as reader:
        assert len(reader) == 2
        for frame in reader:
            assert frame.time == 1.25
            np.testing.assert_allclose(frame.positions, [[1, 2, 3], [4, 5, 6]], atol=1e-5)
            np.testing.assert_allclose(frame.velocities, [[.1, .2, .3], [.4, .5, .6]], atol=1e-5)
            # MDAnalysis converts kJ/(mol nm) to kJ/(mol Å).
            np.testing.assert_allclose(frame.forces, [[.1, -.2, .3], [.4, .5, .6]], atol=1e-5)
            np.testing.assert_allclose(frame.triclinic_dimensions, [[10, 0, 0], [1, 11, 0], [0, 0, 12]], atol=1e-5)
