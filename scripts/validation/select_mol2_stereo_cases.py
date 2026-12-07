#!/usr/bin/env python3
"""Recreate the exposed Open Babel stereo-incompatibility fixture."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('comparison', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    raw = args.comparison.read_bytes()
    comparison = json.loads(gzip.decompress(raw))
    if comparison['rdkit'] != rdBase.rdkitVersion or len(comparison['rows']) != 882:
        parser.error('expected the 882-row comparison with matching RDKit version')
    rows = []
    for row in comparison['rows']:
        if row['old'] == row['expected']:
            continue
        source, actual = map(Chem.MolFromSmiles, (row['expected'], row['old']))
        if source is None or actual is None:
            parser.error('a comparison SMILES cannot be parsed')
        if actual.HasSubstructMatch(source, useChirality=False) \
                and not actual.HasSubstructMatch(source, useChirality=True):
            rows.append({'index': row['index'], 'input': row['expected'],
                         'baseline_openbabel': row['old']})
    fixture = {'selection': 'source matches graph but not stereo under RDKit substructure matching, among 882 exposed charged cases',
               'source_report_sha256': hashlib.sha256(raw).hexdigest(),
               'rdkit': rdBase.rdkitVersion, 'rows': rows}
    args.output.write_text(json.dumps(fixture, indent=2, sort_keys=True) + '\n')
    print(f'{len(rows)} selected')


if __name__ == '__main__':
    main()
