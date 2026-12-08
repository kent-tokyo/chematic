#!/usr/bin/env python3
"""Exercise XTC interoperability with MDTraj in isolated child processes.

Coordinates passed to chematic are Angstrom; MDTraj's low-level interface uses
nanometers. MDTraj and MDAnalysis may share XDR-file ancestry, so this is a
separate consumer/producer check, not an independent format implementation.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

import mdtraj
from mdtraj.formats import XTCTrajectoryFile
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WHEEL_SHA = '125db8d7b8f795ed2a771d5d6f419461e2f9dd21ef74d43311570b9dadbf0d46'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_wheel(wheel):
    if sha(wheel) != WHEEL_SHA or mdtraj.__version__ != '1.11.0':
        raise ValueError('unexpected MDTraj wheel or version')
    root = Path(mdtraj.__file__).resolve().parent.parent
    verified = 0
    with zipfile.ZipFile(wheel) as archive:
        for name in archive.namelist():
            if not name.startswith('mdtraj/') or name.endswith('/') or '__pycache__/' in name or name.endswith('.pyc'):
                continue
            p = root / name
            if not p.is_file() or p.read_bytes() != archive.read(name):
                raise ValueError(f'installed file differs from wheel: {name}')
            verified += 1
    return verified


def worker(binary, atoms, precision):
    rng = np.random.default_rng(20261209 + atoms * 100_000 + precision)
    original = rng.uniform(-20.0, 20.0, (3, atoms, 3))
    # Triclinic rows are lattice vectors, units Angstrom.
    cells = np.asarray([[[40., 0., 0.], [4., 38., 0.], [2., 3., 42.]]] * 3)
    times = np.asarray([0., 1.25, 3.5], dtype=np.float32)
    steps = np.asarray([0, 5, 17], dtype=np.int32)
    frames = [{'positions': original[i].tolist(), 'cell': cells[i].tolist(),
               'time': float(times[i]), 'step': int(steps[i])} for i in range(3)]
    with tempfile.TemporaryDirectory(prefix='chematic-xtc-mdtraj-') as tmp:
        base = Path(tmp)
        job, candidate, reference, decoded = [base / x for x in ('input.json','candidate.xtc','mdtraj.xtc','decoded.json')]
        job.write_text(json.dumps({'precision': precision, 'frames': frames}), encoding='utf-8')
        subprocess.run([str(binary), 'write', str(job), str(candidate)], check=True, timeout=30)
        with XTCTrajectoryFile(str(candidate), mode='r') as stream:
            xyz, actual_times, actual_steps, box = stream.read()
        if xyz.shape != (3, atoms, 3):
            raise ValueError(f'unexpected candidate XTC shape: {xyz.shape}')
        candidate_error = float(np.max(np.abs(xyz.astype(np.float64) * 10 - original)))
        tolerance = (0.00002 if atoms <= 9 else 5.0 / precision + 0.00002)
        if candidate_error > tolerance:
            raise ValueError(f'candidate->MDTraj coordinate error {candidate_error} > {tolerance}')
        np.testing.assert_allclose(box.astype(np.float64) * 10, cells, rtol=0, atol=0.00002)
        np.testing.assert_array_equal(actual_times, times)
        np.testing.assert_array_equal(actual_steps, steps)
        with XTCTrajectoryFile(str(reference), mode='w') as stream:
            stream.write((original / 10).astype(np.float32), time=times, step=steps,
                         box=(cells / 10).astype(np.float32))
        with XTCTrajectoryFile(str(reference), mode='r') as stream:
            ref_xyz, ref_times, ref_steps, ref_box = stream.read()
        subprocess.run([str(binary), 'read', str(reference), str(decoded)], check=True, timeout=30)
        actual = json.loads(decoded.read_text(encoding='utf-8'))
        if len(actual) != 3:
            raise ValueError('unexpected chematic frame count')
        result_xyz = np.asarray([f['positions'] for f in actual], dtype=np.float64)
        result_cells = np.asarray([f['cell'] for f in actual], dtype=np.float64)
        reference_error = float(np.max(np.abs(result_xyz - ref_xyz.astype(np.float64) * 10)))
        if reference_error > 0.00002:
            raise ValueError(f'MDTraj->candidate decode error {reference_error}')
        np.testing.assert_allclose(result_cells, ref_box.astype(np.float64) * 10, rtol=0, atol=0.00002)
        np.testing.assert_array_equal([f['time'] for f in actual], ref_times)
        np.testing.assert_array_equal([f['step'] for f in actual], ref_steps)
        return {'atoms': atoms, 'frames': 3, 'precision_per_nm': precision,
                'candidate_to_mdtraj_max_error_A': candidate_error,
                'mdtraj_to_candidate_max_error_A': reference_error,
                'candidate_xtc_sha256': sha(candidate), 'mdtraj_xtc_sha256': sha(reference),
                'input_sha256': sha(job)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--worker', action='store_true')
    ap.add_argument('--atoms', type=int)
    ap.add_argument('--precision', type=int)
    ap.add_argument('--binary', type=Path, required=True)
    ap.add_argument('--wheel', type=Path)
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    if args.worker:
        if args.atoms is None or args.precision is None:
            ap.error('worker needs atoms and precision')
        print(json.dumps(worker(args.binary.resolve(), args.atoms, args.precision)))
        return
    if args.wheel is None or args.output is None:
        ap.error('wheel and output are required')
    verified = verify_wheel(args.wheel)
    cases = []
    for atoms in (2, 9, 10, 11, 50, 500):
        for precision in (100, 1000, 10000):
            command = [sys.executable, __file__, '--worker', '--binary', str(args.binary.resolve()),
                       '--atoms', str(atoms), '--precision', str(precision)]
            try:
                p = subprocess.run(command, capture_output=True, text=True, timeout=60, check=False,
                                   env=dict(os.environ, RAYON_NUM_THREADS='1'))
                if p.returncode:
                    cases.append({'atoms': atoms, 'precision_per_nm': precision,
                                  'outcome': 'error', 'returncode': p.returncode, 'stderr': p.stderr[-1500:]})
                else:
                    cases.append({'outcome': 'ok', **json.loads(p.stdout)})
            except subprocess.TimeoutExpired:
                cases.append({'atoms': atoms, 'precision_per_nm': precision, 'outcome': 'timeout'})
    report = {'scope': '18 deterministic synthetic cases; separate MDTraj consumer/producer, shared XDR ancestry possible',
              'mdtraj_version': mdtraj.__version__, 'numpy_version': np.__version__,
              'mdtraj_wheel_sha256': WHEEL_SHA, 'mdtraj_files_verified': verified,
              'probe_binary_sha256': sha(args.binary),
              'probe_source_sha256': sha(ROOT / 'crates/chematic-trajectory/examples/xtc_interop_probe.rs'),
              'driver_sha256': sha(Path(__file__)), 'cases': cases}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('cases', len(cases), 'failures', sum(c['outcome'] != 'ok' for c in cases))
    if any(c['outcome'] != 'ok' for c in cases):
        raise SystemExit('XTC interoperability failures; see report')


if __name__ == '__main__':
    main()
