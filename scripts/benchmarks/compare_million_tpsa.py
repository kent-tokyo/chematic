#!/usr/bin/env python3
"""Compare all row outcomes from two bench_million_tpsa.py runs."""
import argparse
import itertools
import json
import math
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference', type=Path)
    p.add_argument('candidate', type=Path)
    p.add_argument('--tolerance', type=float, default=1e-9)
    a = p.parse_args()
    if not math.isfinite(a.tolerance) or a.tolerance < 0:
        p.error('tolerance must be finite and nonnegative')
    counts = {'agree': 0, 'atom_difference': 0, 'tpsa_difference': 0,
              'both_error': 0, 'reference_error': 0, 'candidate_error': 0}
    examples = []
    with a.reference.open() as ref, a.candidate.open() as candidate:
        for line_no, (r, c) in enumerate(itertools.zip_longest(ref, candidate), 1):
            if r is None or c is None:
                raise ValueError('outcome files have different row counts')
            r, c = r.rstrip('\n').split('\t'), c.rstrip('\n').split('\t')
            if len(r) != 2 or len(c) != 2:
                raise ValueError(f'malformed row {line_no}')
            if r[0] == 'ERROR' and c[0] == 'ERROR':
                kind = 'both_error'
            elif r[0] == 'ERROR':
                kind = 'reference_error'
            elif c[0] == 'ERROR':
                kind = 'candidate_error'
            elif int(r[0]) != int(c[0]):
                kind = 'atom_difference'
            elif abs(float(r[1]) - float(c[1])) > a.tolerance:
                kind = 'tpsa_difference'
            else:
                kind = 'agree'
            counts[kind] += 1
            if kind != 'agree' and len(examples) < 20:
                examples.append({'row': line_no, 'reference': r, 'candidate': c})
    print(json.dumps({'counts': counts, 'examples': examples, 'tolerance': a.tolerance}, indent=2))


if __name__ == '__main__':
    main()
