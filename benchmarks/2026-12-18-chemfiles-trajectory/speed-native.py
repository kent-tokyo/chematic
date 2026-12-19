"""Measure two native sequential reader executables in alternating order."""
import argparse
import hashlib
import json
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--chematic', required=True, type=Path)
    parser.add_argument('--chemfiles', required=True, type=Path)
    parser.add_argument('--runs', type=int, default=5)
    parser.add_argument('files', nargs='+', help='format,frames,atoms,path')
    args = parser.parse_args()
    if args.runs < 1:
        parser.error('--runs must be positive')
    binaries = {'chematic': args.chematic.resolve(), 'chemfiles': args.chemfiles.resolve()}
    results = []
    for spec in args.files:
        fmt, count, atoms, name = spec.split(',', 3)
        count, atoms = int(count), int(atoms)
        path = Path(name).resolve()
        if fmt not in ('xtc', 'trr', 'dcd') or count < 1 or atoms < 1:
            parser.error('invalid format, frame count, or atom count')
        row = {'format': fmt, 'filename': path.name, 'bytes': path.stat().st_size,
               'sha256': sha(path), 'expected_frames': count, 'expected_atoms': atoms,
               'runs': []}

        def run(arm):
            command = ([str(binaries[arm]), 'read', fmt, str(path), str(count), str(atoms)]
                       if arm == 'chematic' else
                       [str(binaries[arm]), str(path), str(count), str(atoms)])
            start = time.perf_counter()
            process = subprocess.run(command, capture_output=True, text=True, check=True)
            seconds = time.perf_counter() - start
            outcome = json.loads(process.stdout)
            if outcome['frames'] != count:
                raise ValueError(f'{arm}: frame count mismatch')
            return {'arm': arm, 'seconds': seconds, **outcome}

        # Hashing and warm-up make this a warm-cache test, not a cold-disk test.
        warm = [run('chematic'), run('chemfiles')]
        if abs(warm[0]['checksum'] - warm[1]['checksum']) > 0.0011:
            raise ValueError('warm-up sample checksums disagree')
        for i in range(args.runs):
            order = ('chematic', 'chemfiles') if i % 2 == 0 else ('chemfiles', 'chematic')
            for arm in order:
                result = run(arm)
                if abs(result['checksum'] - warm[0]['checksum']) > 0.0011:
                    raise ValueError(f'{arm}: sample checksum changed')
                row['runs'].append(result)
        row['median_seconds'] = {arm: statistics.median(r['seconds'] for r in row['runs'] if r['arm'] == arm) for arm in binaries}
        results.append(row)
    print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
        'binary_sha256': {arm: sha(path) for arm, path in binaries.items()}},
        'results': results}, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
