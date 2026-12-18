"""Compare original and Rust-written GRO records with MDAnalysis."""
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

import MDAnalysis as mda
import numpy as np

binary = Path(sys.argv[1]).resolve()
data = Path(sys.argv[2]).resolve()
repo = Path(__file__).resolve().parents[2]
fixtures = [('mda-multiframe', data / 'two_water_gro_multiframe.gro'),
            ('mda-velocity', data / 'coordinates/test.gro'),
            ('openbabel-cell', repo / 'crates/chematic-mol/tests/data/hub/cell.ob.gro')]


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def compare(source, output):
    left, right = mda.Universe(str(source)), mda.Universe(str(output))
    a, b = left.trajectory.ts, right.trajectory.ts
    if left.atoms.n_atoms != right.atoms.n_atoms:
        raise ValueError('atom count mismatch')
    return {'atoms': left.atoms.n_atoms, 'source_frames_exposed': len(left.trajectory),
        'output_frames_exposed': len(right.trajectory),
        'names_equal': bool(np.array_equal(left.atoms.names, right.atoms.names)),
        'residues_equal': bool(np.array_equal(left.atoms.resnames, right.atoms.resnames)
                               and np.array_equal(left.atoms.resids, right.atoms.resids)),
        'positions_max_abs_angstrom': float(np.max(np.abs(a.positions - b.positions))),
        'cell_parameters_max_abs': float(np.max(np.abs(a.dimensions - b.dimensions))),
        'velocities_present': [a.has_velocities, b.has_velocities],
        'velocities_max_abs': float(np.max(np.abs(a.velocities - b.velocities)))
            if a.has_velocities and b.has_velocities else None}


rows = []
with tempfile.TemporaryDirectory(prefix='chematic-gro-mda-') as temp:
    for name, source in fixtures:
        output = Path(temp) / (name + '.gro')
        with output.open('wb') as stream:
            subprocess.run([str(binary), str(source)], stdout=stream, check=True)
        rows.append({'fixture': name, 'source_sha256': sha(source), 'output_sha256': sha(output),
                     'comparison': compare(source, output)})
print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
    'mdanalysis': mda.__version__, 'numpy': np.__version__, 'binary_sha256': sha(binary)},
    'results': rows}, indent=2, allow_nan=False))
