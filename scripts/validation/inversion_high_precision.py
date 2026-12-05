#!/usr/bin/env python3
"""High-precision reference for almost-collinear UFF inversion gradients."""
import argparse
import hashlib
import json
from pathlib import Path
import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'crates/chematic-3d/tests/fixtures/rdkit-sequential-inversion/rdkit-2026.09.3-macos-arm64.json'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    mp.mp.dps = 80
    source = json.loads(SOURCE.read_text())
    result = []
    for index, row in enumerate(source['rows']):
        if index % 64 not in range(8, 20):
            continue
        pos = [mp.mpf(v) for v in row['coordinates']]
        scale = mp.mpf(row['scale'])
        force = scale * (mp.mpf(50) if row['carbonyl'] else mp.mpf(6)) / 3

        def energy(*coords):
            vectors = [[coords[3*i+k] - coords[3+k] for k in range(3)] for i in (0, 2, 3)]
            a, b, w = vectors
            normal = [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]
            cosine = sum(normal[k]*w[k] for k in range(3)) / mp.sqrt(sum(v*v for v in normal)*sum(v*v for v in w))
            return force * (1 - mp.sqrt(1 - cosine*cosine))

        gradient = [float(mp.diff(lambda x: energy(*(pos[:i] + [x] + pos[i+1:])), pos[i])) for i in range(12)]
        result.append({'source_index': index, 'atomic_number': row['atomic_number'],
                       'carbonyl': row['carbonyl'], 'scale': row['scale'],
                       'coordinates': row['coordinates'], 'gradient': gradient})
    args.output.write_text(json.dumps({'mpmath_version': mp.__version__, 'decimal_digits': mp.mp.dps,
                                      'source_sha256': sha(SOURCE), 'generator_sha256': sha(__file__),
                                      'rows': result}, separators=(',', ':'), allow_nan=False) + '\n')
    print(len(result), 'high-precision reference gradients')


if __name__ == '__main__':
    main()
