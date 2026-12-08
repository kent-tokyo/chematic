#!/usr/bin/env python3
"""Read MDTraj-generated XTC through chematic CLI and verify with ASE."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile

import ase
from ase.io import read
import mdtraj
from mdtraj.formats import XTCTrajectoryFile
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ASE_SHA = '77fd0e609bd3868006d4bb3bb95cdc4081d9e292ac84f6c9fb564b5751d2689e'
MDTRAJ_SHA = '125db8d7b8f795ed2a771d5d6f419461e2f9dd21ef74d43311570b9dadbf0d46'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_wheel(wheel, package, prefix, expected):
    if sha(wheel) != expected:
        raise ValueError('unexpected wheel hash')
    root = Path(package.__file__).resolve().parent.parent
    count = 0
    with zipfile.ZipFile(wheel) as archive:
        for name in archive.namelist():
            if not name.startswith(prefix + '/') or name.endswith('/') or '__pycache__/' in name or name.endswith('.pyc'):
                continue
            path = root / name
            if not path.is_file() or path.read_bytes() != archive.read(name):
                raise ValueError(f'wheel file mismatch: {name}')
            count += 1
    if count == 0:
        raise ValueError('wheel package files missing')
    return count


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--binary', type=Path, required=True)
    ap.add_argument('--mdtraj-wheel', type=Path, required=True)
    ap.add_argument('--ase-wheel', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if ase.__version__ != '3.26.0' or mdtraj.__version__ != '1.11.0':
        raise ValueError('unexpected ASE or MDTraj version')
    verified = {'ase': verify_wheel(args.ase_wheel, ase, 'ase', ASE_SHA),
                'mdtraj': verify_wheel(args.mdtraj_wheel, mdtraj, 'mdtraj', MDTRAJ_SHA)}
    outcomes = []
    with tempfile.TemporaryDirectory(prefix='chematic-xtc-extxyz-ase-') as temp:
        root = Path(temp)
        for n in (9, 10, 50, 500):
            rng = np.random.default_rng(20261209 + n)
            xyz = rng.uniform(-2., 2., (3, n, 3)).astype(np.float32)
            boxes = np.asarray([[[4.,0.,0.], [.4,3.8,0.], [.2,.3,4.2]]] * 3, dtype=np.float32)
            times = np.asarray([.25, 1.25, 3.5], dtype=np.float32)
            steps = np.asarray([3, 5, 17], dtype=np.int32)
            input_path = root / f'{n}.xtc'
            elements_path = root / f'{n}.elements'
            symbols = (['C', 'O', 'N', 'H'] * ((n + 3) // 4))[:n]
            elements_path.write_text(' '.join(symbols), encoding='utf-8')
            with XTCTrajectoryFile(str(input_path), 'w') as stream:
                stream.write(xyz, time=times, step=steps, box=boxes)
            with XTCTrajectoryFile(str(input_path), 'r') as stream:
                reference_xyz, reference_times, reference_steps, reference_boxes = stream.read()
            for pbc in [None, *itertools.product((False, True), repeat=3)]:
                name = 'omitted' if pbc is None else ''.join('T' if x else 'F' for x in pbc)
                target = root / f'{n}-{name}.xyz'
                cmd = [str(args.binary.resolve()), 'trajectory-xtc-to-extxyz', '--input', str(input_path),
                       '--output', str(target), '--elements', str(elements_path)]
                if pbc is not None:
                    cmd += ['--pbc', ' '.join('T' if x else 'F' for x in pbc)]
                process = subprocess.run(cmd, text=True, capture_output=True, timeout=60, check=False)
                if process.returncode:
                    raise ValueError(f'converter failed for {n} {name}: {process.stderr[-1000:]}')
                frames = read(str(target), index=':', format='extxyz')
                if len(frames) != 3:
                    raise ValueError('frame count mismatch')
                errors = []
                for index, frame in enumerate(frames):
                    if frame.get_chemical_symbols() != symbols:
                        raise ValueError('element order mismatch')
                    errors.append(float(np.max(np.abs(frame.positions - reference_xyz[index].astype(np.float64) * 10))))
                    np.testing.assert_allclose(frame.cell.array, reference_boxes[index].astype(np.float64) * 10,
                                               rtol=0, atol=0.00002)
                    np.testing.assert_allclose(frame.info['time_ps'], reference_times[index], rtol=0, atol=1e-6)
                    if frame.info['step'] != reference_steps[index]:
                        raise ValueError('step mismatch')
                    precision = frame.info.get('xtc_precision_per_nm')
                    if precision != (None if n <= 9 else 1000):
                        raise ValueError(f'unexpected precision: {precision}')
                    expected_pbc = (True, True, True) if pbc is None else pbc
                    np.testing.assert_array_equal(frame.pbc, expected_pbc)
                if max(errors) > 0.00002:
                    raise ValueError(f'coordinate mismatch: {max(errors)}')
                header = target.read_text(encoding='utf-8').splitlines()[1]
                if ('pbc=' in header) != (pbc is not None):
                    raise ValueError('periodicity field presence mismatch')
                outcomes.append({'atoms': n, 'frames': len(frames), 'requested_pbc': name,
                                 'ase_pbc': list(map(bool, frames[0].pbc)),
                                 'precision_per_nm': None if n <= 9 else 1000,
                                 'max_coordinate_difference_A': max(errors),
                                 'input_xtc_sha256': sha(input_path), 'output_extxyz_sha256': sha(target)})
    report = {'scope': 'synthetic MDTraj XTC through unmerged CLI into ASE; not all XTC/XYZ implementations',
              'mdtraj': mdtraj.__version__, 'ase': ase.__version__, 'numpy': np.__version__,
              'mdtraj_wheel_sha256': MDTRAJ_SHA, 'ase_wheel_sha256': ASE_SHA,
              'wheel_files_verified': verified, 'binary_sha256': sha(args.binary),
              'driver_sha256': sha(Path(__file__)),
              'cli_source_sha256': sha(ROOT / 'crates/chematic-cli/src/trajectory_cli.rs'),
              'cases': outcomes}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('cases', len(outcomes), 'frames', sum(x['frames'] for x in outcomes))


if __name__ == '__main__':
    main()
