"""Independent skew-cell angle and torsion values from MDAnalysis 2.11.0."""
import numpy as np
from MDAnalysis.lib.distances import calc_angles, calc_dihedrals
from MDAnalysis.lib.mdamath import triclinic_box

cell = triclinic_box(np.array([10., 0., 0.]), np.array([2., 9., 0.]), np.array([1., 1., 8.]))
a, b, c, d = (np.array(x) for x in ([9.3, .1, .2], [.2, .3, .4], [2.1, 8.7, .5], [3.2, 8.9, 7.4]))
print(calc_angles(a, b, c, box=cell), calc_dihedrals(a, b, c, d, box=cell))
