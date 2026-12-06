#!/usr/bin/env python3
"""Compare Node WASM MOL2 export with a previously saved 400-row export."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('baseline', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    candidate = json.loads(args.candidate.read_bytes())
    baseline = json.loads(args.baseline.read_bytes())
    if len(candidate['target']) != 15 or len(candidate['corpus']) != 400 or len(baseline) != 400:
        parser.error('expected 15 targets and 400 paired corpus rows')
    counts, differences = Counter(), []
    for group in ('target', 'corpus'):
        for row in candidate[group]:
            if 'error' in row:
                raise ValueError(f"WASM conversion failed: {row['i']}: {row['error']}")
            source = Chem.MolFromSmiles(row['smiles'])
            actual = Chem.MolFromMol2Block(row['mol2'])
            if source is None or actual is None:
                raise ValueError(f"RDKit parse failed: {group} {row['i']}")
            expected = Chem.MolToSmiles(source)
            observed = Chem.MolToSmiles(actual)
            counts[f'{group}_rows'] += 1
            counts[f'{group}_exact'] += observed == expected
            if group == 'corpus':
                old = baseline[row['i']]
                if old['i'] != row['i'] or old['smiles'] != row['smiles']:
                    raise ValueError('baseline does not match candidate input order')
                old_mol = Chem.MolFromMol2Block(old['mol2'])
                if old_mol is None:
                    raise ValueError(f"baseline parse failed: {row['i']}")
                previous = Chem.MolToSmiles(old_mol)
                counts['corpus_unchanged'] += previous == observed
                if previous != observed:
                    differences.append({'i': row['i'], 'before': previous, 'after': observed})
    result = {'rdkit': rdBase.rdkitVersion,
              'candidate_sha256': hashlib.sha256(args.candidate.read_bytes()).hexdigest(),
              'baseline_sha256': hashlib.sha256(args.baseline.read_bytes()).hexdigest(),
              'counts': dict(counts), 'differences': differences}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
