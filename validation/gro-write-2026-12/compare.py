"""Round-trip GRO fixtures with the Rust example and compare via chemfiles."""
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

import chemfiles
import numpy as np

binary = Path(sys.argv[1]).resolve()
mda = Path(sys.argv[2]).resolve()
repo = Path(__file__).resolve().parents[2]
fixtures = [
    ('mda-multiframe', mda / 'two_water_gro_multiframe.gro'),
    ('mda-velocity', mda / 'coordinates/test.gro'),
    ('openbabel-cell', repo / 'crates/chematic-mol/tests/data/hub/cell.ob.gro'),
]


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def compare(source, output):
    with chemfiles.Trajectory(str(source)) as a, chemfiles.Trajectory(str(output)) as b:
        if a.nsteps != b.nsteps:
            raise ValueError('frame count mismatch')
        rows = []
        for _ in range(a.nsteps):
            left, right = a.read(), b.read()
            if len(left.positions) != len(right.positions):
                raise ValueError('atom count mismatch')
            names = [atom.name for atom in left.atoms] == [atom.name for atom in right.atoms]
            def residues(frame):
                return [(r.name, r.id) if r is not None else None
                        for r in (frame.topology.residue_for_atom(i) for i in range(len(frame.positions)))]
            rows.append({'atoms': len(left.positions), 'names_equal': names,
                'residues_equal': residues(left) == residues(right),
                'positions_max_abs_angstrom': float(np.max(np.abs(left.positions - right.positions))),
                'cell_max_abs_angstrom': float(np.max(np.abs(left.cell.matrix - right.cell.matrix))),
                'velocities_present': [left.has_velocities(), right.has_velocities()],
                'velocities_max_abs': float(np.max(np.abs(left.velocities - right.velocities)))
                    if left.has_velocities() and right.has_velocities() else None})
        return rows


results = []
with tempfile.TemporaryDirectory(prefix='chematic-gro-check-') as temp:
    for name, source in fixtures:
        output = Path(temp) / (name + '.gro')
        with output.open('wb') as stream:
            subprocess.run([str(binary), str(source)], stdout=stream, check=True)
        results.append({'fixture': name, 'source_sha256': sha(source),
                        'output_sha256': sha(output), 'frames': compare(source, output)})
print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
    'chemfiles': chemfiles.__version__, 'numpy': np.__version__, 'binary_sha256': sha(binary)},
    'results': results}, indent=2, allow_nan=False))
