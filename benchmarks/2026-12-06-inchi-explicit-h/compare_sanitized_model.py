#!/usr/bin/env python3
"""Compare hydrogen-only and sanitized SMILES standard InChI profiles."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import platform
import sys
import chematic


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--sha256', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    raw = args.reference.read_bytes()
    if sha(raw) != args.sha256:
        parser.error('reference hash mismatch')
    data = json.loads(gzip.decompress(raw))
    counts = Counter()
    changed = []
    for row in data['rows']:
        if not row.get('inchi'):
            continue
        try:
            mol = chematic.from_smiles(row['smiles'])
        except Exception:
            counts['parse_error'] += 1
            continue
        try:
            before = mol.standard_inchi_rdkit_hydrogen_model
        except RuntimeError:
            before = None
        try:
            after = mol.standard_inchi_rdkit_smiles_model
        except RuntimeError:
            after = None
        expected = row['inchi']
        counts['rows'] += 1
        counts['old_match'] += before == expected
        counts['new_match'] += after == expected
        counts['new_errors'] += after is None
        if before != after:
            counts['changed'] += 1
            counts['improved'] += after == expected and before != expected
            counts['regressed'] += before == expected and after != expected
            changed.append({'index': row['index'], 'old_match': before == expected,
                            'new_match': after == expected, 'new_error': after is None})
    extension = Path(chematic.chematic.__file__)
    result = {'reference_sha256': sha(raw), 'reference_metadata': {k: v for k, v in data.items() if k != 'rows'},
              'extension_sha256': sha(extension.read_bytes()), 'script_sha256': sha(Path(__file__).read_bytes()),
              'python': sys.version, 'platform': platform.platform(), 'counts': dict(sorted(counts.items())),
              'changed': changed}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
