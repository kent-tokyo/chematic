#!/usr/bin/env python3
"""Compare default seeded coordinate hashes with a recorded per-molecule baseline."""
import argparse
import gzip
import hashlib
import json
import platform
import struct
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as native


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--candidate-wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    extension = Path(native.__file__)
    with zipfile.ZipFile(args.candidate_wheel) as wheel:
        names = [n for n in wheel.namelist() if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or hashlib.sha256(wheel.read(names[0])).hexdigest() != digest(extension):
            raise ValueError('loaded extension does not match the candidate wheel')
    with gzip.open(args.baseline, 'rt') as f:
        baseline = json.load(f)
    rows = []
    for row in baseline['rows']:
        if row['status'] != 'ok':
            continue
        item = {'sample': row['sample'], 'index': row['index'], 'smiles': row['smiles'],
                'baseline_hash': row['coordinate_sha256']}
        try:
            coords = chematic.from_smiles(row['smiles']).add_hydrogens().rdkit_embed(random_seed=42)
            item['candidate_hash'] = hashlib.sha256(b''.join(struct.pack('<d', x) for p in coords for x in p)).hexdigest()
            item['equal'] = item['candidate_hash'] == item['baseline_hash']
        except Exception as exc:
            item['error'] = f'{type(exc).__name__}: {exc}'
        rows.append(item)
    result = {'platform': platform.platform(), 'chematic': chematic.__version__, 'module': chematic.__file__,
              'extension': str(extension), 'extension_sha256': digest(extension),
              'baseline_sha256': digest(args.baseline), 'candidate_wheel_sha256': digest(args.candidate_wheel),
              'script_sha256': digest(Path(__file__)), 'rows': rows}
    args.output.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False) + '\n')
    print(len(rows), 'cases,', sum(r.get('equal', False) for r in rows), 'identical,',
          sum('error' in r for r in rows), 'errors')


if __name__ == '__main__':
    main()
