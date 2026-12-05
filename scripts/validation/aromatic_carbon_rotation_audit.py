#!/usr/bin/env python3
"""Audit a checked MMFF retry under proper axis rotations and translation."""
import argparse
import hashlib
import itertools
import json
import math
import platform
import sys
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as extension


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with zipfile.ZipFile(args.wheel) as archive:
        names = [n for n in archive.namelist()
                 if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or digest(archive.read(names[0])) != digest(Path(extension.__file__).read_bytes()):
            raise ValueError('loaded extension does not match the specified wheel')
    data = json.loads(args.fixture.read_text(encoding='utf-8'))
    molecule = chematic.from_smiles(data['smiles']).add_hydrogens()
    rows = []
    for permutation in itertools.permutations(range(3)):
        inversions = sum(permutation[i] > permutation[j] for i in range(3) for j in range(i + 1, 3))
        parity = (-1) ** inversions
        for signs in itertools.product((-1, 1), repeat=3):
            if parity * math.prod(signs) != 1:
                continue
            coords = [[signs[i] * point[permutation[i]] + offset
                       for i, offset in enumerate((11.0, -7.0, 4.0))] for point in data['coords']]
            row = {'permutation': permutation, 'signs': signs}
            for label, retry in (('before', 0), ('after', 500)):
                try:
                    report = molecule.optimize_embedded_mmff_checked_report(
                        [coords], max_mmff_iters=500, repair_mmff_iters=retry)
                    if len(report['conformers']) != 1:
                        raise ValueError('expected one checked conformer')
                    conformer = report['conformers'][0]
                    field = molecule.mmff_force_field(conformer['coordinates'])
                    actual = field.energy()
                    if conformer['energy'] is None or not math.isclose(
                            conformer['energy'], actual, rel_tol=0.0, abs_tol=1e-9):
                        raise ValueError('reported and actual energy differ')
                    gradient = max(abs(v) for vector in field.gradient() for v in vector)
                    row[label] = {'status': conformer['status'], 'outcome': conformer['outcome'],
                                  'energy': actual, 'max_gradient': gradient,
                                  'coordinates': conformer['coordinates']}
                except Exception as error:
                    row[label] = {'error': f'{type(error).__name__}: {error}'}
            rows.append(row)
    if len(rows) != 24:
        raise ValueError('expected 24 proper rotations')
    output = {'python': sys.version, 'platform': platform.platform(),
              'fixture_sha256': digest(args.fixture.read_bytes()),
              'wheel_sha256': digest(args.wheel.read_bytes()),
              'extension_sha256': digest(Path(extension.__file__).read_bytes()),
              'script_sha256': digest(Path(__file__).read_bytes()), 'rows': rows}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n', encoding='utf-8')
    print('rotations', len(rows), 'errors', sum('error' in r[k] for r in rows for k in ('before', 'after')))


if __name__ == '__main__':
    main()
