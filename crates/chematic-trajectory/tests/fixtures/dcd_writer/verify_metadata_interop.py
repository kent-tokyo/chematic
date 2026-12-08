"""Check the nonzero-start DCD fixture with MDAnalysis and MDTraj."""
import sys
import warnings

import MDAnalysis
import mdtraj
import numpy as np
from MDAnalysis.coordinates.DCD import DCDReader
from mdtraj.formats import DCDTrajectoryFile

assert MDAnalysis.__version__ == '2.11.0'
assert mdtraj.__version__ == '1.11.0'
path = f'{sys.argv[1]}-metadata.dcd'
expected_positions = np.array([
    [[1., 2., 3.], [4., 5., 6.]],
    [[2., 2., 3.], [4., 6., 6.]],
    [[3., 2., 3.], [4., 7., 6.]],
])
expected_lengths = np.array([[10., 11., 12.], [11., 12., 13.], [12., 13., 14.]])
expected_angles = np.tile([60., 80., 100.], (3, 1))
with warnings.catch_warnings():
    warnings.simplefilter('ignore', DeprecationWarning)
    with DCDReader(path) as reader:
        assert len(reader) == 3
        assert reader._file.header['istart'] == 3
        assert reader._file.header['nsavc'] == 2
        np.testing.assert_allclose(reader.dt, 2., atol=1e-6)
        for index, ts in enumerate(reader):
            np.testing.assert_allclose(ts.time, 3. + 2. * index, atol=1e-6)
            np.testing.assert_allclose(ts.positions, expected_positions[index], atol=1e-6)
            np.testing.assert_allclose(ts.dimensions[:3], expected_lengths[index], atol=1e-5)
            np.testing.assert_allclose(ts.dimensions[3:], expected_angles[index], atol=1e-5)
with DCDTrajectoryFile(path) as reader:
    positions, lengths, angles = reader.read()
    np.testing.assert_allclose(positions, expected_positions, atol=1e-6)
    np.testing.assert_allclose(lengths, expected_lengths, atol=1e-5)
    np.testing.assert_allclose(angles, expected_angles, atol=1e-5)
print('MDAnalysis 2.11.0 and MDTraj 1.11.0 matched nonzero-start DCD fixture')
