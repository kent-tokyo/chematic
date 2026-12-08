#!/usr/bin/env python3
"""Check 600 seeded periodic nearest distances against bounded enumeration."""
import argparse
import hashlib
import itertools
import math
from pathlib import Path
import random
import zipfile

import chematic
import chematic.chematic as native


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wheel', type=Path, required=True)
    args = parser.parse_args()
    native_bytes = Path(native.__file__).read_bytes()
    with zipfile.ZipFile(args.wheel) as wheel:
        names = [n for n in wheel.namelist() if n.startswith('chematic/') and n.endswith('.so')]
        if len(names) != 1 or wheel.read(names[0]) != native_bytes:
            raise ValueError('loaded native extension does not match the wheel')
    rng = random.Random(104729)
    shifts = tuple(itertools.product(range(-5, 6), repeat=3))
    maximum_error = 0.0
    for row in range(600):
        ax, by, cz = (rng.uniform(3, 15) for _ in range(3))
        if row % 2:
            by = -by
        cell = [[ax, 0., 0.], [rng.uniform(-.7, .7) * ax, by, 0.],
                [rng.uniform(-.7, .7) * ax, rng.uniform(-.7, .7) * abs(by), cz]]
        fractional = [rng.uniform(-2., 2.) for _ in range(3)]
        delta = [sum(fractional[j] * cell[j][i] for j in range(3)) for i in range(3)]
        start = [rng.uniform(-1e4, 1e4) for _ in range(3)]
        end = [start[i] + delta[i] for i in range(3)]
        actual = chematic.periodic_spatial_nearest([start, end], [0], [1], cell)[0][2]
        displacement = [end[i] - start[i] for i in range(3)]
        expected = min(math.hypot(*(displacement[i] + sum(s[j] * cell[j][i]
                                                            for j in range(3))
                                    for i in range(3))) for s in shifts)
        # For any unenumerated image, some |s_i| >= 6. Reciprocal vectors
        # bound Cartesian length below by |fractional_i + s_i| / |reciprocal_i|.
        volume = dot(cell[0], cross(cell[1], cell[2]))
        reciprocal = [[v / volume for v in cross(cell[(i + 1) % 3], cell[(i + 2) % 3])]
                      for i in range(3)]
        frac = [dot(displacement, r) for r in reciprocal]
        lower_bound = min((6 - abs(frac[i])) / math.hypot(*reciprocal[i]) for i in range(3))
        if lower_bound <= expected + 1e-10:
            raise AssertionError(f'row {row}: image search bound is inconclusive')
        error = abs(actual - expected)
        maximum_error = max(maximum_error, error)
        if error > 1e-9:
            raise AssertionError(f'row {row}: got {actual}, expected {expected}')
    print(f'600 cases passed; max absolute error {maximum_error:.17g} angstrom')
    print(f'wheel SHA-256: {hashlib.sha256(args.wheel.read_bytes()).hexdigest()}')
    print(f'loaded native SHA-256: {hashlib.sha256(native_bytes).hexdigest()}')


if __name__ == '__main__':
    main()
