"""Read CHEMATIC_TRR_FROM_FRAME_EXPORT with MDAnalysis 2.11.0."""
import sys
import MDAnalysis
import numpy as np
from MDAnalysis.coordinates.TRR import TRRReader

assert MDAnalysis.__version__ == '2.11.0'
with TRRReader(sys.argv[1]) as reader:
    assert len(reader) == 1
    frame = reader[0]
    np.testing.assert_allclose(frame.positions, [[1, 2, 3], [4, 5, 6]], atol=1e-5)
    np.testing.assert_allclose(frame.velocities, [[.1, .2, .3], [.4, .5, .6]], atol=1e-5)
    # MDAnalysis exposes forces in kJ/(mol Å), as does the common Frame.
    np.testing.assert_allclose(frame.forces, [[1.2, -.3, 0], [.4, .5, .6]], atol=1e-5)
    np.testing.assert_allclose(frame.triclinic_dimensions, [[10, 0, 0], [1, 11, 0], [0, 0, 12]], atol=1e-5)
    assert frame.time == 1.25
    assert frame.data['step'] == 42
    assert frame.data['lambda'] == 0.25
print('MDAnalysis 2.11.0 matched common-frame TRR units and metadata')
