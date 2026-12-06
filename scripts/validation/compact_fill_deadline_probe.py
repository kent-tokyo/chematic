#!/usr/bin/env python3
"""Compare compact fill and RDKit using per-arm warmed wall deadlines.

The deadline includes request transfer, parsing, embedding, minimization,
selection and JSON response serialization. Startup, imports, warmup and
parent-side scoring are excluded. Timeouts return no partial ensemble.
"""
import argparse
import gzip
import hashlib
import json
import os
import platform
import selectors
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ARMS = ('rdkit', 'primary', 'fill')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_line_until(stream, deadline):
    data = bytearray()
    with selectors.DefaultSelector() as selector:
        selector.register(stream, selectors.EVENT_READ)
        while True:
            remaining = deadline - time.monotonic()
            if remaining <= 0 or not selector.select(remaining):
                raise TimeoutError('worker deadline expired')
            chunk = os.read(stream.fileno(), 65536)
            if not chunk:
                raise EOFError('worker exited before a complete frame')
            data.extend(chunk)
            if data.endswith(b'\n'):
                return bytes(data)


def serve():
    import chematic
    from rdkit import Chem, RDLogger
    import compact_fill_geometry_probe as geometry
    RDLogger.DisableLog('rdApp.*')
    cm = chematic.from_smiles('CCO').add_hydrogens()
    rm = Chem.AddHs(Chem.MolFromSmiles('CCO'))
    geometry.rdkit_ensemble(rm, 42)
    cm.compact_conformer_ensemble(1, candidates=2, random_seed=42, max_iters=10)
    cm.compact_conformer_ensemble_with_fill(1, candidates=2, random_seed=42, max_iters=10)
    print('ready', flush=True)
    request = json.loads(sys.stdin.buffer.readline())
    try:
        if request['arm'] == 'rdkit':
            mol = Chem.AddHs(Chem.MolFromSmiles(request['smiles']))
            result = geometry.rdkit_ensemble(mol, request['seed'])
        else:
            mol = chematic.from_smiles(request['smiles']).add_hydrogens()
            options = dict(candidates=50, rms_threshold=1.0, random_seed=request['seed'], max_iters=500)
            if request['arm'] == 'primary':
                result = mol.compact_conformer_ensemble(10, **options)
            elif request['arm'] == 'fill':
                result = mol.compact_conformer_ensemble_with_fill(10, **options, fill_rms_threshold=0.5)
            else:
                raise ValueError('unknown arm')
        result['outcome'] = 'ok' if result['conformers'] else 'empty'
    except Exception as exc:
        result = {'outcome': 'error', 'error': f'{type(exc).__name__}: {exc}'}
    print(json.dumps(result, allow_nan=False), flush=True)


def run_worker(request, deadline_s, startup_timeout=30.0):
    env = os.environ.copy()
    for key in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        env[key] = '1'
    with tempfile.TemporaryFile() as errors:
        process = subprocess.Popen([sys.executable, '-s', __file__, '--worker'],
                                   stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=errors, env=env)
        try:
            try:
                ready = read_line_until(process.stdout, time.monotonic() + startup_timeout)
            except (TimeoutError, EOFError) as exc:
                return {'outcome': 'startup_error', 'error': str(exc)}
            if ready != b'ready\n':
                return {'outcome': 'startup_error', 'error': f'unexpected readiness frame: {ready[:200]!r}'}
            start = time.monotonic()
            try:
                process.stdin.write(json.dumps(request).encode() + b'\n')
                process.stdin.flush()
            except (BrokenPipeError, OSError) as exc:
                return {'outcome': 'error', 'error': f'worker request failed: {exc}'}
            try:
                response = read_line_until(process.stdout, start + deadline_s)
            except TimeoutError:
                return {'outcome': 'timeout', 'wall_s': time.monotonic() - start}
            except EOFError as exc:
                return {'outcome': 'error', 'error': str(exc)}
            elapsed = time.monotonic() - start
            if elapsed > deadline_s:
                return {'outcome': 'timeout', 'wall_s': elapsed}
            try:
                result = json.loads(response)
            except (ValueError, UnicodeDecodeError) as exc:
                return {'outcome': 'error', 'error': f'invalid worker frame: {exc}'}
            result['wall_s'] = elapsed
            return result
        finally:
            if process.poll() is None:
                process.kill()
            process.communicate()


def main():
    if sys.argv[1:] == ['--worker']:
        serve()
        return
    import chematic
    from rdkit import Chem, RDLogger, rdBase
    import compact_fill_geometry_probe as geometry
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sdf', type=Path, help='gzip-compressed SDF')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--deadline', type=float, default=1.0)
    args = parser.parse_args()
    if not 0 < args.deadline < 3600 or rdBase.rdkitVersion != '2026.09.3' or chematic.__version__ != '1.3.0':
        parser.error('invalid deadline or library version')
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(args.sdf, 'rb') as stream:
        refs = list(Chem.ForwardSDMolSupplier(stream))
    if not refs or any(r is None for r in refs) or len({r.GetProp('_Name') for r in refs}) != len(refs):
        parser.error('unreadable or duplicated inputs')
    extension = next(Path(chematic.__file__).parent.glob('*.so'))
    metadata = {'record': 'metadata', 'inputs': len(refs), 'seeds': [42, 43],
                'deadline_s': args.deadline, 'script_sha256': sha(__file__),
                'geometry_probe_sha256': sha(geometry.__file__), 'sdf_sha256': sha(args.sdf),
                'stereo_verifier_sha256': sha(geometry.platinum_stereo_strict.__file__),
                'extension_sha256': sha(extension), 'rdkit_extension_sha256': sha(rdBase.__file__),
                'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion}
    with args.output.open('x') as stream:
        stream.write(json.dumps(metadata, allow_nan=False) + '\n')
        stream.flush()
        ordinal = 0
        for ref in refs:
            smiles = ref.GetProp('smiles')
            heavy = Chem.MolFromSmiles(smiles)
            cm = chematic.from_smiles(smiles).add_hydrogens()
            rm = Chem.AddHs(heavy)
            if not geometry.verify_indexed_graph(cm, rm):
                raise ValueError(f"indexed graph mismatch: {ref.GetProp('_Name')}")
            for seed in (42, 43):
                row = {'record': 'row', 'name': ref.GetProp('_Name'), 'smiles': smiles, 'seed': seed,
                       'order': list(ARMS[ordinal % 3:] + ARMS[:ordinal % 3]), 'arms': {}}
                for arm in row['order']:
                    result = run_worker({'arm': arm, 'smiles': smiles, 'seed': seed}, args.deadline)
                    if result['outcome'] == 'ok':
                        result['scored'] = geometry.evaluate(ref, heavy, result)
                        result.pop('conformers')
                    row['arms'][arm] = result
                stream.write(json.dumps(row, allow_nan=False) + '\n')
                stream.flush()
                ordinal += 1
                print(f'{ordinal}/{2*len(refs)} {row["name"]} seed={seed} '
                      + ' '.join(f'{a}:{row["arms"][a]["outcome"]}' for a in ARMS), flush=True)


if __name__ == '__main__':
    main()
