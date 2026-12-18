"""Compare Python whole-file trajectory reads; inputs are external fixture paths."""
import argparse
import hashlib
import json
import platform
import statistics
import sys
import time
from pathlib import Path

import chematic
import chemfiles
import numpy as np


def read_chematic(path, fmt):
    frames = chematic.read_trajectory(path.read_bytes(), fmt, dcd_cell_angles='auto')
    positions = [frame['positions'] for frame in frames]
    return positions


def read_chemfiles(path, _fmt):
    with chemfiles.Trajectory(str(path)) as trajectory:
        positions = []
        for _ in range(trajectory.nsteps):
            frame = trajectory.read()
            positions.append(frame.positions.tolist())
        return positions


def signature(positions):
    if not positions:
        raise ValueError('empty trajectory')
    atoms = len(positions[0])
    if not atoms or any(len(frame) != atoms for frame in positions):
        raise ValueError('empty or inconsistent atom count')
    # This is an inexpensive repeatability check, not a full coordinate comparison.
    checksum = sum(frame[i][axis] for frame in positions for i in (0, atoms - 1) for axis in range(3))
    return {'frames': len(positions), 'atoms': atoms, 'sample_coordinate_sum': checksum}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('files', nargs='+', help='format=path (xtc, trr, dcd)')
    parser.add_argument('--runs', type=int, default=3)
    args = parser.parse_args()
    if args.runs < 1:
        parser.error('--runs must be positive')
    results = []
    arms = {'chematic': read_chematic, 'chemfiles': read_chemfiles}
    for item in args.files:
        fmt, name = item.split('=', 1)
        if fmt not in ('xtc', 'trr', 'dcd'):
            parser.error('format must be xtc, trr or dcd')
        path = Path(name)
        raw = path.read_bytes()  # hash and warm the filesystem cache
        row = {'format': fmt, 'filename': path.name, 'bytes': len(raw),
               'sha256': hashlib.sha256(raw).hexdigest(), 'runs': []}
        del raw
        # Warm up both implementations and compare all coordinates before timing.
        warm = {arm: read(path, fmt) for arm, read in arms.items()}
        expected = {arm: signature(positions) for arm, positions in warm.items()}
        if (expected['chematic']['frames'], expected['chematic']['atoms']) != (
                expected['chemfiles']['frames'], expected['chemfiles']['atoms']):
            raise ValueError('cross-reader frame or atom count differs')
        maximum = max(float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
                      for a, b in zip(warm['chematic'], warm['chemfiles']))
        if maximum > 1e-4:
            raise ValueError(f'cross-reader coordinate difference exceeds tolerance: {maximum}')
        row['max_position_error_angstrom'] = maximum
        del warm
        for run in range(args.runs):
            order = ('chematic', 'chemfiles') if run % 2 == 0 else ('chemfiles', 'chematic')
            for arm in order:
                start = time.perf_counter()
                positions = arms[arm](path, fmt)
                elapsed = time.perf_counter() - start
                sig = signature(positions)
                if sig != expected[arm]:
                    raise ValueError(f'{arm} changed results across runs')
                del positions
                row['runs'].append({'arm': arm, 'seconds': elapsed, **sig})
        a, b = expected['chematic'], expected['chemfiles']
        if a['frames'] != b['frames'] or a['atoms'] != b['atoms']:
            raise ValueError('cross-reader frame or atom count differs')
        row['sample_coordinate_sum_difference'] = abs(a['sample_coordinate_sum'] - b['sample_coordinate_sum'])
        row['median_seconds'] = {arm: statistics.median(r['seconds'] for r in row['runs'] if r['arm'] == arm) for arm in arms}
        results.append(row)
    print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
        'chematic': chematic.__version__, 'chemfiles': chemfiles.__version__, 'numpy': np.__version__},
        'results': results}, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
