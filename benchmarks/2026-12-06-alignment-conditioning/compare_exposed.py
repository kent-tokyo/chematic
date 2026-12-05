#!/usr/bin/env python3
"""Compare paired atom-order fits on the previously exposed #1612 seed coordinates."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import chematic
import numpy as np

SHA = '07afe7d6ea0805518bb973c399427a74fada09654d511c7d4bbe2895df9c9ad7'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate', type=Path, required=True, help='uncompressed candidate.jsonl from #1612')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    raw = args.candidate.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        parser.error('candidate input hash mismatch')
    rows = [json.loads(line) for line in raw.splitlines()][1:]
    if len(rows) != 138:
        parser.error('unexpected input count')
    errors = []
    for row in rows:
        for first, second in itertools.combinations(row['report']['entries'], 2):
            if first.get('coordinates') is None or second.get('coordinates') is None:
                continue
            mobile = np.asarray(first['coordinates'], dtype=float)
            reference = np.asarray(second['coordinates'], dtype=float)
            mobile -= mobile.mean(axis=0)
            reference -= reference.mean(axis=0)
            u, _, vt = np.linalg.svd(mobile.T @ reference)
            rotation = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt
            expected = np.sqrt(np.mean(np.sum((mobile @ rotation - reference) ** 2, axis=1)))
            _, actual = chematic.align_coords(mobile.tolist(), reference.tolist())
            errors.append(abs(float(actual - expected)))
    result = {'candidate_sha256': SHA, 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'pairs': len(errors), 'max_rms_error': max(errors, default=0),
              'errors_over_1e-9': sum(x > 1e-9 for x in errors)}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result, sort_keys=True))


if __name__ == '__main__':
    main()
