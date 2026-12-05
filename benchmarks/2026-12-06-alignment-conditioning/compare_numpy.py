#!/usr/bin/env python3
"""Compare source-build alignment with NumPy SVD on seeded synthetic clouds."""
import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
import numpy as np


def proper_fit(mobile, reference):
    mobile = mobile - mobile.mean(axis=0)
    reference = reference - reference.mean(axis=0)
    u, _, vt = np.linalg.svd(mobile.T @ reference)
    rotation = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt
    return float(np.sqrt(np.mean(np.sum((mobile @ rotation - reference) ** 2, axis=1))))


def evaluate(pairs):
    max_error = max_distortion = 0.0
    over_1e_6 = count = 0
    for mobile, reference in pairs:
        aligned, actual = chematic.align_coords(mobile.tolist(), reference.tolist())
        aligned = np.asarray(aligned)
        expected = proper_fit(mobile, reference)
        error = abs(actual - expected)
        original_dist = np.linalg.norm(mobile[:, None] - mobile[None, :], axis=2)
        aligned_dist = np.linalg.norm(aligned[:, None] - aligned[None, :], axis=2)
        max_error = max(max_error, error)
        max_distortion = max(max_distortion, float(np.max(np.abs(original_dist - aligned_dist))))
        over_1e_6 += error > 1e-6
        count += 1
    return {'pairs': count, 'max_rms_error': max_error, 'errors_over_1e_6': over_1e_6,
            'max_distance_distortion': max_distortion}


def rotation(rng):
    u, _, vt = np.linalg.svd(rng.normal(size=(3, 3)))
    return u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    groups = {}
    rng = np.random.default_rng(6719)
    for thickness in (1.0, 1e-2, 1e-4, 1e-6, 1e-8, 0.0):
        def samples():
            for _ in range(1000):
                reference = rng.normal(size=(8, 3)) * [1, 1, thickness]
                mobile = reference @ rotation(rng) + rng.normal(size=3)
                yield mobile, reference
        groups['rigid_thickness_' + str(thickness)] = evaluate(samples())
    rng = np.random.default_rng(416271)
    for kind in ('independent', 'reflected', 'near_line', 'small_scale'):
        def samples():
            for _ in range(3000):
                scale = ([1, 1e-5, 1e-8] if kind == 'near_line' else
                         [1e-6] * 3 if kind == 'small_scale' else [1] * 3)
                reference = rng.normal(size=(8, 3)) * scale
                if kind == 'independent':
                    mobile = rng.normal(size=(8, 3)) * scale
                elif kind == 'reflected':
                    mobile = reference * [-1, 1, 1] + rng.normal(size=3)
                else:
                    mobile = reference @ rotation(rng) + rng.normal(size=3)
                yield mobile, reference
        groups[kind] = evaluate(samples())
    extension = Path(chematic.chematic.__file__)
    result = {'python': sys.version, 'platform': platform.platform(), 'numpy': np.__version__,
              'extension_sha256': hashlib.sha256(extension.read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), 'groups': groups}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + '\n')
    print(json.dumps(groups, sort_keys=True))


if __name__ == '__main__':
    main()
