"""Compare a bounded collection of MDAnalysisTests trajectories to chemfiles."""
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
import chemfiles
import numpy as np

root = Path(sys.argv[1]).resolve()
files = sorted(p for p in root.rglob('*') if p.suffix.lower() in {'.xtc', '.trr', '.dcd'})
rows = []
for path in files:
    row = {'path': str(path.relative_to(root)), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'bytes': path.stat().st_size}
    fmt = path.suffix[1:].lower()
    try:
        candidate = chematic.read_trajectory(path.read_bytes(), fmt)
        row['chematic_frames'] = len(candidate)
    except Exception as exc:
        row['default_error'] = f'{type(exc).__name__}: {exc}'
        if fmt != 'dcd':
            rows.append(row)
            continue
        try:
            candidate = chematic.read_trajectory(path.read_bytes(), fmt, dcd_cell_angles='degrees')
            row['chematic_frames'] = len(candidate)
            row['dcd_cell_angles'] = 'degrees'
        except Exception as fallback:
            row['chematic_error'] = f'{type(fallback).__name__}: {fallback}'
            rows.append(row)
            continue
    try:
        with chemfiles.Trajectory(str(path)) as trajectory:
            reference = [trajectory.read() for _ in range(trajectory.nsteps)]
        row['chemfiles_frames'] = len(reference)
        if len(candidate) != len(reference):
            row['error'] = 'frame count mismatch'
            rows.append(row)
            continue
        pos_err, cell_err, shape_err = 0.0, 0.0, False
        compared_cells = 0
        for c, r in zip(candidate, reference):
            positions = np.asarray(c['positions'])
            if positions.shape != r.positions.shape:
                shape_err = True
                break
            if positions.size:
                pos_err = max(pos_err, float(np.max(np.abs(positions - r.positions))))
            if c['cell'] is not None and r.cell.shape != chemfiles.CellShape.Infinite:
                # Both libraries expose cell vectors in opposite matrix orientations.
                gram_a = np.asarray(c['cell']) @ np.asarray(c['cell']).T
                gram_b = np.asarray(r.cell.matrix).T @ np.asarray(r.cell.matrix)
                cell_err = max(cell_err, float(np.max(np.abs(gram_a - gram_b))))
                compared_cells += 1
            elif (c['cell'] is None) != (r.cell.shape == chemfiles.CellShape.Infinite):
                row['cell_presence_mismatch'] = True
        row.update(max_position_error_angstrom=pos_err, max_cell_gram_error_angstrom2=cell_err,
                   cells_compared=compared_cells, shape_mismatch=shape_err)
    except (Exception, chemfiles.ChemfilesError) as exc:
        row['chemfiles_error'] = f'{type(exc).__name__}: {exc}'
    rows.append(row)
print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
    'chematic': chematic.__version__, 'chemfiles': chemfiles.__version__,
    'numpy': np.__version__, 'dcd_cell_angles': 'cosines'}, 'rows': rows}, indent=2, allow_nan=False))
