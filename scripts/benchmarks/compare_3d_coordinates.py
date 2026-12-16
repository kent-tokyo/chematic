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
        for x in point:
            try:
                valid = not isinstance(x, bool) and isinstance(x, (int, float)) and math.isfinite(x)
            except OverflowError:
                valid = False
            if not valid:
                raise ValueError('coordinates must be finite numbers')


class _ScaledSquares:
    """Streaming sum of squares without squaring large components."""
    def __init__(self):
        self.scale = 0.0
        self.sum_squares = 0.0

    def add(self, value):
        value = abs(value)
        if not value:
            return
        if value > self.scale:
            self.sum_squares = 1.0 + self.sum_squares * (self.scale / value) ** 2
            self.scale = value
        else:
            self.sum_squares += (value / self.scale) ** 2

    def rms(self, count):
        return self.scale * math.sqrt(self.sum_squares / count) if count else 0.0


def compare(reference, candidate):
    validate_coordinates(reference)
    validate_coordinates(candidate)
    if len(reference) != len(candidate):
        raise ValueError('coordinate counts differ')
    max_component = 0.0
    component_squares = _ScaledSquares()
    for p, q in zip(reference, candidate):
        for a, b in zip(p, q):
            try:
                diff = float(a - b)
            except OverflowError:
                raise ValueError('coordinate difference overflow') from None
            if not math.isfinite(diff):
                raise ValueError('coordinate difference overflow')
            max_component = max(max_component, abs(diff))
            component_squares.add(diff)
    pair_count = 0
    max_pair = 0.0
    pair_squares = _ScaledSquares()
    for i in range(len(reference)):
        for j in range(i):
            try:
                a = math.hypot(*(float(x - y) for x, y in zip(reference[i], reference[j])))
                b = math.hypot(*(float(x - y) for x, y in zip(candidate[i], candidate[j])))
            except OverflowError:
                raise ValueError('pair distance overflow') from None
            if not math.isfinite(a) or not math.isfinite(b):
                raise ValueError('pair distance overflow')
            diff = a - b
            max_pair = max(max_pair, abs(diff))
            pair_squares.add(diff)
            pair_count += 1
    # Divide before squaring to avoid overflowing finite RMS values.
    atom_rms = component_squares.rms(len(reference))
    pair_rms = pair_squares.rms(pair_count)
    if not math.isfinite(atom_rms) or not math.isfinite(pair_rms):
        raise ValueError('RMS difference overflow')
    return {
        'atoms': len(reference),
        'max_absolute_component_difference': max_component,
        'unfitted_atom_rms_distance': atom_rms,
        'pair_count': pair_count,
        'max_pair_distance_difference': max_pair,
        'pair_distance_rms_difference': pair_rms,
    }


def compare_orientations(reference, candidate, centres, epsilon=1e-8):
    """Compare signed volumes for explicitly ordered quadruples of atom indices."""
    validate_coordinates(reference)
    validate_coordinates(candidate)
    if len(reference) != len(candidate) or not isinstance(centres, list):
        raise ValueError('coordinate counts or stereo centre list are invalid')
    try:
        valid_epsilon = (not isinstance(epsilon, bool) and isinstance(epsilon, (int, float))
                         and math.isfinite(epsilon) and epsilon >= 0)
    except OverflowError:
        valid_epsilon = False
    if not valid_epsilon:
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
        try:
            valid = math.isfinite(a) and math.isfinite(b)
        except OverflowError:
            valid = False
        if not valid:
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
