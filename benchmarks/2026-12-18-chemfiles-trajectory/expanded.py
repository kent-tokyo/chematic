"""Compare Chematic and chemfiles independently on two pinned fixture corpora."""
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
import chemfiles
import numpy as np

rows = []
for source in sys.argv[1:]:
    name, root = source.split('=', 1)
    root = Path(root).resolve()
    for path in sorted(p for p in root.rglob('*') if p.suffix.lower() in {'.dcd', '.xtc', '.trr'} and 'bad' not in p.parts):
        data = path.read_bytes()
        row = {'source': name, 'path': str(path.relative_to(root)), 'sha256': hashlib.sha256(data).hexdigest(), 'bytes': len(data)}
        fmt = path.suffix[1:].lower()
        candidate = None
        try:
            kwargs = {'dcd_cell_angles': 'auto'} if fmt == 'dcd' else {}
            candidate = chematic.read_trajectory(data, fmt, **kwargs)
            row['chematic_frames'] = len(candidate)
        except Exception as exc:
            row['chematic_error'] = f'{type(exc).__name__}: {exc}'.replace(str(root), '<root>')
        try:
            with chemfiles.Trajectory(str(path)) as trajectory:
                row['chemfiles_frames'] = trajectory.nsteps
                if candidate is not None:
                    if len(candidate) != trajectory.nsteps:
                        row['frame_count_mismatch'] = True
                    pos_err, cell_err, compared_cells = 0.0, 0.0, 0
                    for i in range(trajectory.nsteps):
                        ref = trajectory.read()
                        if i >= len(candidate):
                            continue
                        c = candidate[i]
                        positions = np.asarray(c['positions'])
                        if positions.shape != ref.positions.shape:
                            row['shape_mismatch'] = True
                            continue
                        if positions.size:
                            pos_err = max(pos_err, float(np.max(np.abs(positions - ref.positions))))
                        if c['cell'] is not None and ref.cell.shape != chemfiles.CellShape.Infinite:
                            a = np.asarray(c['cell'])
                            b = np.asarray(ref.cell.matrix)
                            cell_err = max(cell_err, float(np.max(np.abs(a @ a.T - b.T @ b))))
                            compared_cells += 1
                        elif (c['cell'] is None) != (ref.cell.shape == chemfiles.CellShape.Infinite):
                            row['cell_presence_mismatch'] = True
                    row.update(max_position_error_angstrom=pos_err, max_cell_gram_error_angstrom2=cell_err, cells_compared=compared_cells)
                else:
                    for _ in range(trajectory.nsteps):
                        trajectory.read()
        except (Exception, chemfiles.ChemfilesError) as exc:
            row['chemfiles_error'] = f'{type(exc).__name__}: {exc}'.replace(str(root), '<root>')
        rows.append(row)
print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(), 'chematic': chematic.__version__, 'chemfiles': chemfiles.__version__, 'numpy': np.__version__, 'dcd_cell_angles': 'auto'}, 'rows': rows}, indent=2, allow_nan=False))
