#!/usr/bin/env python3
"""Generate scalar Gaussian reference values from a pinned macOS RDKit wheel.

The accompanying shim calls C++ symbols that are not a stable public ABI.
Compile and run only with the exact library identified below, in a separate
process. Importing RDKit first supplies the Python symbols needed by the wheel.
"""
import argparse
import ctypes
import hashlib
import json
import math
import platform
import re
from pathlib import Path

from rdkit.Chem import rdDistGeom  # noqa: F401

LIBRARY_SHA256 = 'a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53'
PROFILES = [
    {'heights': [0.149, 0.782], 'positions': [1.113, 3.142], 'widths': [0.624, 0.225]},
    {'heights': [0.233, 0.511, 0.039], 'positions': [1.771, 3.142, 6.283], 'widths': [0.65, 0.22, 0.347]},
    {'heights': [0.017, 0.972, 0.026], 'positions': [0.837, 1.897, 6.283], 'widths': [0.664, 0.263, 0.191]},
    {'heights': [2.305], 'positions': [0.0], 'widths': [0.251]},
]
ANGLES = [0.0, 1e-8, 0.1, 0.37, 1.0, 1.23456789, math.pi / 2,
          2.1, 3.0, math.pi - 1e-8, math.pi]
TABLES = {
    'gaussTorsionPreferences_v4.h': ('f16a03b5bd97bfd02fd8175fc7b19540000636db02d7e10b6e68185c3ba14e6b', 365),
    'gaussTorsionPreferences_v4_smallrings.h': ('7274c1508c8b59eb7dc6ed738576697b82edd3686d7165cf6a444d9a13f5dd94', 101),
    'gaussTorsionPreferences_v4_macrocycles.h': ('be190aaf473c03eca569ec883726b6d4d1591442cc34aabd5bc69f711a4b0a12', 367),
}


def read_profiles(directory):
    pattern = re.compile(r'\{"([^"\n]*)",\s*\{([^{}]*)\},\s*\{([^{}]*)\},\s*\{([^{}]*)\}\}')
    profiles = []
    for name, (expected_hash, count) in TABLES.items():
        data = (directory / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected_hash:
            raise ValueError(f'{name}: source hash mismatch')
        matches = pattern.findall(data.decode('utf-8'))
        if len(matches) != count:
            raise ValueError(f'{name}: expected {count} profiles, got {len(matches)}')
        def number(value):
            value = value.strip()
            return {'PI': math.pi, 'PI*2': 2 * math.pi}[value] if value in ('PI', 'PI*2') else float(value)
        for _, heights, positions, widths in matches:
            values = [[number(x) for x in part.split(',')] for part in (heights, positions, widths)]
            if not (len(values[0]) == len(values[1]) == len(values[2])):
                raise ValueError(f'{name}: inconsistent profile lengths')
            profiles.append(dict(zip(('heights', 'positions', 'widths'), values)))
    return profiles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shim', required=True, type=Path)
    parser.add_argument('--library', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--table-dir', type=Path, help='hash-pinned RDKit source headers for all 833 profiles')
    args = parser.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64':
        raise SystemExit('This probe requires macOS arm64')
    if hashlib.sha256(args.library.read_bytes()).hexdigest() != LIBRARY_SHA256:
        raise SystemExit('RDKit library hash mismatch')
    shim = ctypes.CDLL(str(args.shim))
    ptr = ctypes.POINTER(ctypes.c_double)
    shim.evaluate.argtypes = [ctypes.c_size_t, ptr, ptr, ptr, ctypes.c_double, ptr]
    shim.evaluate.restype = None

    def evaluate(profile, phi):
        n = len(profile['heights'])
        arrays = [(ctypes.c_double * n)(*profile[k]) for k in ('heights', 'positions', 'widths')]
        out = (ctypes.c_double * 2)()
        shim.evaluate(n, *arrays, phi, out)
        return list(out)

    rows = []
    profiles = read_profiles(args.table_dir) if args.table_dir else PROFILES
    angles = [0.0, 1.0, 2.0, math.pi] if args.table_dir else ANGLES
    for profile in profiles:
        if args.table_dir:
            for index in range(180):
                if not all(math.isfinite(x) for x in evaluate(profile, index * math.pi / 179)):
                    raise ValueError(f'non-finite RDKit grid entry at {index}: {profile}')
        for phi in angles:
            norm = phi * 179 / math.pi
            index = min(int(norm), 178)
            t = norm - index
            left = evaluate(profile, index * math.pi / 179)
            right = evaluate(profile, (index + 1) * math.pi / 179)
            rows.append({'profile': profile, 'phi': phi, 'direct': evaluate(profile, phi),
                         'lookup': [a * (1 - t) + b * t for a, b in zip(left, right)]})
    if args.table_dir:
        grouped = []
        for start in range(0, len(rows), len(angles)):
            group = rows[start:start + len(angles)]
            grouped.append({'profile': group[0]['profile'],
                            'samples': [[r['phi'], *r['direct'], *r['lookup']] for r in group]})
        output = json.dumps({'library_sha256': LIBRARY_SHA256, 'rows': grouped}, separators=(',', ':'))
    else:
        output = json.dumps({'library_sha256': LIBRARY_SHA256, 'rows': rows}, indent=2)
    args.output.write_text(output + '\n')
    print(f'{len(rows)} reference values')


if __name__ == '__main__':
    main()
