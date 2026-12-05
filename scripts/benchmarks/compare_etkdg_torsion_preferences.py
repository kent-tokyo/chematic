#!/usr/bin/env python3
"""Compare ordered ET torsion atom indices, signs and values across reports."""
import argparse
import hashlib
import json
from pathlib import Path


def keyed(rows):
    result = {}
    for row in rows:
        index = row['index']
        if index in result:
            raise ValueError(f'duplicate index {index}')
        result[index] = row
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rdkit-stage', required=True, type=Path)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    rdkit_bytes = args.rdkit_stage.read_bytes()
    source_bytes = args.source.read_bytes()
    reference = keyed(json.loads(rdkit_bytes)['census'])
    source = keyed(json.loads(source_bytes))
    if reference.keys() != source.keys():
        raise ValueError('source and reference case indices differ')
    mismatches = []
    for index, row in reference.items():
        expected = [{key: torsion[key] for key in ('atomIndices', 'V', 'signs')}
                    for torsion in row['torsions']]
        actual = source[index]
        if 'error' in actual or actual.get('torsions') != expected:
            mismatches.append({'index': index, 'reference_count': len(expected),
                               'source_count': len(actual.get('torsions', [])),
                               'error': actual.get('error')})
    result = {'cases': len(reference), 'mismatches': mismatches,
              'rdkit_stage_sha256': hashlib.sha256(rdkit_bytes).hexdigest(),
              'source_sha256': hashlib.sha256(source_bytes).hexdigest()}
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(f"{len(reference)} cases, {len(mismatches)} mismatches")
    if mismatches:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
