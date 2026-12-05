#!/usr/bin/env python3
"""Compare checked MMFF retries on a fixed set of preembedded coordinates."""
import argparse
import gzip
import hashlib
import json
import platform
import sys
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as extension


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with zipfile.ZipFile(args.wheel) as archive:
        names = [n for n in archive.namelist()
                 if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or digest(archive.read(names[0])) != digest(Path(extension.__file__).read_bytes()):
            raise ValueError('loaded extension does not match the specified wheel')
    raw = gzip.decompress(args.input.read_bytes())
    corpus = json.loads(raw)
    output = {'input_sha256': digest(raw), 'wheel_sha256': digest(args.wheel.read_bytes()),
              'extension_sha256': digest(Path(extension.__file__).read_bytes()),
              'script_sha256': digest(Path(__file__).read_bytes()), 'python': sys.version,
              'platform': platform.platform(), 'version': chematic.__version__,
              'max_mmff_iters': 500, 'repair_mmff_iters': 500, 'rows': []}
    seen = set()
    for row in corpus['rows']:
        if row['index'] in seen:
            raise ValueError('duplicate input index')
        seen.add(row['index'])
        entry = {'index': row['index'], 'name': row['name'], 'smiles': row['smiles']}
        try:
            molecule = chematic.from_smiles(row['smiles']).add_hydrogens()
            entry['report'] = molecule.optimize_embedded_mmff_checked_report(
                [row['coords']], max_mmff_iters=500, repair_mmff_iters=500)
        except Exception as error:
            entry['error'] = f'{type(error).__name__}: {error}'
        output['rows'].append(entry)
    if len(output['rows']) != len(corpus['rows']):
        raise ValueError('incomplete output')
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n', encoding='utf-8')
    print('rows', len(output['rows']), 'errors', sum('error' in row for row in output['rows']))


if __name__ == '__main__':
    main()
