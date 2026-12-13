#!/usr/bin/env python3
"""Compare ordered 3D coordinates without assuming identical orientations.

Inputs are JSON arrays of [x, y, z] in the same atom order. Pairwise distance
differences are invariant under rigid rotation and translation. Optional
explicitly ordered atom quadruples compare their signed volumes to detect local
orientation flips. These diagnostics do not assess energy or conformer quality.
"""
import argparse
import json
import math
from pathlib import Path


def validate_coordinates(coords):
    if not isinstance(coords, list) or not coords:
        raise ValueError('coordinates must contain at least one atom')
    for point in coords:
        if not isinstance(point, list) or len(point) != 3:
            raise ValueError('every atom must have three coordinates')
        if any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) for x in point):
            raise ValueError('coordinates must be finite numbers')


def compare(reference, candidate):
    validate_coordinates(reference)
    validate_coordinates(candidate)
    if len(reference) != len(candidate):
        raise ValueError('coordinate counts differ')
    component_diffs = [a - b for p, q in zip(reference, candidate) for a, b in zip(p, q)]
    distance_diffs = []
    for i in range(len(reference)):
        for j in range(i):
            distance_diffs.append(math.dist(reference[i], reference[j]) - math.dist(candidate[i], candidate[j]))
    return {
        'atoms': len(reference),
        'max_absolute_component_difference': max(map(abs, component_diffs)),
        'unfitted_atom_rms_distance': math.sqrt(sum(x * x for x in component_diffs) / len(reference)),
        'pair_count': len(distance_diffs),
        'max_pair_distance_difference': max(map(abs, distance_diffs), default=0.0),
        'pair_distance_rms_difference': math.sqrt(sum(x * x for x in distance_diffs) / len(distance_diffs)) if distance_diffs else 0.0,
    }


def compare_orientations(reference, candidate, centres, epsilon=1e-8):
    """Compare signed volumes for explicitly ordered quadruples of atom indices."""
    validate_coordinates(reference)
    validate_coordinates(candidate)
    if len(reference) != len(candidate) or not isinstance(centres, list):
        raise ValueError('coordinate counts or stereo centre list are invalid')
    if isinstance(epsilon, bool) or not isinstance(epsilon, (int, float)) or not math.isfinite(epsilon) or epsilon < 0:
        raise ValueError('invalid volume tolerance')

    def volume(coords, indices):
        a, b, c, d = [coords[i] for i in indices]
        x, y, z = [[p[k] - d[k] for k in range(3)] for p in (a, b, c)]
        return (x[0] * (y[1] * z[2] - y[2] * z[1])
                - x[1] * (y[0] * z[2] - y[2] * z[0])
                + x[2] * (y[0] * z[1] - y[1] * z[0]))

    out = {'same': [], 'inverted': [], 'degenerate': []}
    for indices in centres:
        if (not isinstance(indices, list) or len(indices) != 4
                or any(type(i) is not int or not 0 <= i < len(reference) for i in indices)
                or len(set(indices)) != 4):
            raise ValueError('each stereo centre needs four distinct atom indices')
        a, b = volume(reference, indices), volume(candidate, indices)
        if not math.isfinite(a) or not math.isfinite(b):
            raise ValueError('non-finite signed volume')
        kind = 'degenerate' if abs(a) <= epsilon or abs(b) <= epsilon else 'same' if (a > 0) == (b > 0) else 'inverted'
        out[kind].append(indices)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('--stereo-centres', type=Path, help='JSON array of ordered four-atom index arrays')
    parser.add_argument('--volume-tolerance', type=float, default=1e-8, help='degenerate signed-volume threshold in cubic angstroms')
    args = parser.parse_args()
    try:
        reference = json.loads(args.reference.read_text())
        candidate = json.loads(args.candidate.read_text())
        result = compare(reference, candidate)
        if args.stereo_centres:
            result['orientation'] = compare_orientations(reference, candidate,
                json.loads(args.stereo_centres.read_text()), args.volume_tolerance)
    except (OSError, ValueError, TypeError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
