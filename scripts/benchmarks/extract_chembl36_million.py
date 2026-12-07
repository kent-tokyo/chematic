#!/usr/bin/env python3
"""Extract the first million SMILES from the pinned ChEMBL 36 parquet mirror."""
import argparse
import hashlib
import json
from pathlib import Path
import pyarrow.parquet as pq

HASHES = (
    '8f67f8bf77ede98e90c7da06b7764e99cffc9c8a35a75af24d074c7f15d9e281',
    '4c6c478c00f37bedec3433c5fc1ad3b89f71cc6118004f7cdeff5af98b09d09e',
)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('part0', type=Path)
    p.add_argument('part1', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    for path, expected in zip((a.part0, a.part1), HASHES):
        with path.open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != expected:
                raise ValueError(f'parquet checksum mismatch: {path}')
    count = 0
    digest = hashlib.sha256()
    with a.output.open('wb') as out:
        for path in (a.part0, a.part1):
            for batch in pq.ParquetFile(path).iter_batches(columns=['canonical_smiles'], batch_size=8192):
                for value in batch.column(0).to_pylist():
                    if count == 1_000_000:
                        break
                    if not value or '\n' in value or '\r' in value:
                        raise ValueError(f'missing or invalid SMILES at row {count + 1}')
                    line = (value + '\n').encode()
                    out.write(line)
                    digest.update(line)
                    count += 1
                if count == 1_000_000:
                    break
            if count == 1_000_000:
                break
    if count != 1_000_000:
        raise ValueError(f'expected 1,000,000 rows; found {count}')
    print(json.dumps({'rows': count, 'sha256': digest.hexdigest()}))


if __name__ == '__main__':
    main()
