"""Compare a known CHARMM shape-matrix DCD cell with chemfiles."""
import hashlib
import json
import sys
from pathlib import Path

import chematic
import chemfiles
import numpy as np

path = Path(sys.argv[1])
data = path.read_bytes()
frames = chematic.read_trajectory(data, 'dcd', dcd_cell_angles='charmm-matrix')
errors = []
with chemfiles.Trajectory(str(path)) as reference:
    if len(frames) != reference.nsteps:
        raise ValueError('frame count mismatch')
    for frame in frames:
        cell = np.asarray(frame['cell'])
        ref = np.asarray(reference.read().cell.matrix)
        errors.append(float(np.max(np.abs(cell @ cell.T - ref.T @ ref))))
print(json.dumps({'sha256': hashlib.sha256(data).hexdigest(), 'frames': len(frames),
                  'max_cell_gram_error_angstrom2': max(errors)}, indent=2))
