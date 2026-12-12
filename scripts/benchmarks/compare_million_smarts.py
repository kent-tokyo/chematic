#!/usr/bin/env python3
"""Compare per-row atom counts and 100-bit SMARTS match masks."""
import argparse
import itertools
import json
import re
from pathlib import Path


def parse_outcome(line, line_no):
    fields = line.rstrip('\r\n').split('\t')
    if len(fields) != 2:
        raise ValueError(f'malformed row {line_no}')
    if fields[0] == 'ERROR':
        if not fields[1]:
            raise ValueError(f'missing error at row {line_no}')
    elif not re.fullmatch(r'[0-9]+', fields[0]) or not re.fullmatch(r'[0-9a-f]{25}', fields[1]):
        raise ValueError(f'invalid SMARTS evidence at row {line_no}')
    return fields


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference', type=Path)
    p.add_argument('candidate', type=Path)
    a = p.parse_args()
    counts = {'agree': 0, 'atom_difference': 0, 'mask_difference': 0,
              'both_error': 0, 'reference_error': 0, 'candidate_error': 0}
    bit_differences = 0
    examples = []
    with a.reference.open() as ref, a.candidate.open() as candidate:
        for line_no, (r, c) in enumerate(itertools.zip_longest(ref, candidate), 1):
            if r is None or c is None:
                raise ValueError('outcome files have different row counts')
            r, c = parse_outcome(r, line_no), parse_outcome(c, line_no)
            if r[0] == 'ERROR' and c[0] == 'ERROR':
                kind = 'both_error'
            elif r[0] == 'ERROR':
                kind = 'reference_error'
            elif c[0] == 'ERROR':
                kind = 'candidate_error'
            else:
                rm, cm = int(r[1], 16), int(c[1], 16)
                bit_differences += (rm ^ cm).bit_count()
                if int(r[0]) != int(c[0]):
                    kind = 'atom_difference'
                elif rm != cm:
                    kind = 'mask_difference'
                else:
                    kind = 'agree'
            counts[kind] += 1
            if kind != 'agree' and len(examples) < 20:
                examples.append({'row': line_no, 'reference': r, 'candidate': c})
    print(json.dumps({'counts': counts, 'different_query_results': bit_differences,
                      'examples': examples}, indent=2))


if __name__ == '__main__':
    main()
