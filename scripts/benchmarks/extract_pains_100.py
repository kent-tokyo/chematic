#!/usr/bin/env python3
"""Extract the first 100 PAINS SMARTS from the pinned RDKit data file."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

EXPECTED = '806e4328cdc7ccae7453b043b9254fda4615a996ac221092a56ae7369cb54f7c'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--mixed', action='store_true',
                   help='combine the search lane general queries with PAINS')
    a = p.parse_args()
    with a.source.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != EXPECTED:
            raise ValueError('unexpected PAINS source checksum')
    with a.source.open(newline='') as f:
        patterns = [r[0].strip() for r in csv.reader(f) if r and r[0].strip()][:100]
    if len(patterns) != 100:
        raise ValueError('expected 100 nonempty patterns')
    if a.mixed:
        from bench_published_search_lane import QUERIES
        patterns = QUERIES + patterns[:100 - len(QUERIES)]
    a.output.write_text(json.dumps(patterns, indent=2) + '\n')
    print(json.dumps({'patterns': len(patterns),
                      'sha256': hashlib.sha256('\n'.join(patterns).encode()).hexdigest()}))


if __name__ == '__main__':
    main()
