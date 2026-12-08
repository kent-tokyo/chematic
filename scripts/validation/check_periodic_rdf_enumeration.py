#!/usr/bin/env python3
"""Compare periodic RDF results against explicit image and shell calculations."""
import argparse
import hashlib
import itertools
import math
from pathlib import Path
import zipfile

import chematic
import chematic.chematic as native
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wheel', type=Path, required=True)
    args = parser.parse_args()
    native_bytes = Path(native.__file__).read_bytes()
    with zipfile.ZipFile(args.wheel) as wheel:
        libraries = [n for n in wheel.namelist() if n.startswith('chematic/') and n.endswith('.so')]
        if len(libraries) != 1 or wheel.read(libraries[0]) != native_bytes:
            raise ValueError('loaded native extension does not match the wheel')
    rng = np.random.default_rng(620231)
    shifts = np.array(list(itertools.product(range(-5, 6), repeat=3)), dtype=float)
    references, targets = [0, 1, 2, 3], [2, 3, 4, 5, 6]
    pairs = [(i, j) for i in references for j in targets if i != j]
    cutoff, bins = 3., 8
    maximum_error, observed = 0., 0
    for case in range(100):
        accumulator = chematic.TrajectoryRdf(8, references, targets, cutoff, bins,
                                            max_pairs_per_frame=100)
        counts = np.zeros(bins, dtype=np.int64)
        density = 0.
        for frame in range(5):
            ax, by, cz = rng.uniform(8, 14, size=3)
            if (case + frame) % 2:
                by = -by
            cell = np.array([[ax, 0., 0.], [rng.uniform(-.25, .25) * ax, by, 0.],
                             [rng.uniform(-.25, .25) * ax,
                              rng.uniform(-.25, .25) * abs(by), cz]])
            fractional = rng.uniform(0, 1, (8, 3)) + rng.integers(-1, 2, (8, 3))
            positions = fractional @ cell + rng.uniform(-500, 500, size=3)
            accumulator.push(positions.tolist(), cell.tolist())
            inverse = np.linalg.inv(cell)
            reciprocal = inverse.T
            images = shifts @ cell
            for i, j in pairs:
                delta = positions[j] - positions[i]
                carts = delta + images
                distance = np.sqrt(np.einsum('ij,ij->i', carts, carts)).min()
                frac = delta @ inverse
                lower = min((6 - abs(frac[k])) / np.linalg.norm(reciprocal[k]) for k in range(3))
                if lower <= distance + 1e-10:
                    raise AssertionError(f'case {case}, frame {frame}: incomplete image bound')
                if distance < cutoff:
                    counts[int(distance / cutoff * bins)] += 1
            density += len(pairs) / abs(np.linalg.det(cell))
        result = accumulator.result()
        edges = np.linspace(0, cutoff, bins + 1)
        expected = counts / ((4 * math.pi / 3) * np.diff(edges ** 3) * density)
        coordination = np.cumsum(counts) / (5 * len(references))
        np.testing.assert_array_equal(result['counts'], counts)
        np.testing.assert_allclose(result['bin_edges'], edges, rtol=0, atol=1e-14)
        np.testing.assert_allclose(result['rdf'], expected, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(result['coordination'], coordination, rtol=0, atol=1e-14)
        assert result['frame_count'] == 5
        observed += int(sum(counts))
        maximum_error = max(maximum_error, float(np.max(np.abs(np.array(result['rdf']) - expected))))
    print(f'100 cases, 500 frames, {len(pairs)} ordered pairs/frame; {observed} counted')
    print(f'max absolute RDF error {maximum_error:.17g}; NumPy {np.__version__}')
    print(f'wheel SHA-256 {hashlib.sha256(args.wheel.read_bytes()).hexdigest()}')
    print(f'loaded native SHA-256 {hashlib.sha256(native_bytes).hexdigest()}')


if __name__ == '__main__':
    main()
