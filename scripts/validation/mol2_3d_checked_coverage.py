#!/usr/bin/env python3
"""Evaluate checked 3D MOL2 on the exposed 400-row triage's lost-stereo cases."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('classification', help='report.json from the 400-row MOL2 triage')
    ap.add_argument('corpus')
    ap.add_argument('output')
    args = ap.parse_args()
    RDLogger.DisableLog('rdApp.*')
    source = Path(args.corpus).read_bytes()
    if hashlib.sha256(source).hexdigest() != 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f':
        raise ValueError('unexpected corpus')
    reference = json.loads(Path(args.classification).read_text())
    if reference['rows'] != 400:
        raise ValueError('expected the 400-row classification')
    indices = {r['i'] for r in reference['differences'] if 'atom_stereo_lost' in r['flags']}
    smiles = [line.split()[0] for line in source.decode('utf-8').splitlines() if line.strip()]
    results, counts = [], Counter()
    for index in sorted(indices):
        text = smiles[index]
        try:
            output = chematic.smiles_to_mol2_3d_checked(text, random_seed=42, max_seeds=2)
        except ValueError as exc:
            error = str(exc)
            kind = ('identity_mismatch' if 'identity differs' in error else
                    'readback_rejected' if 'read-back' in error else 'embedding_or_input_rejected')
            results.append({'i': index, 'result': kind, 'error': error})
            counts[kind] += 1
            continue
        before, after = Chem.MolFromSmiles(text), Chem.MolFromMol2Block(output)
        if before is None or after is None:
            results.append({'i': index, 'result': 'rdkit_parse_failed'})
            counts['rdkit_parse_failed'] += 1
            continue
        expected, actual = Chem.MolToSmiles(before), Chem.MolToSmiles(after)
        kind = 'exact' if expected == actual else 'different'
        results.append({'i': index, 'result': kind, 'expected': expected, 'actual': actual})
        counts[kind] += 1
    report = {'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
              'seed': 42, 'max_seeds': 2, 'counts': dict(counts), 'rows': results}
    Path(args.output).write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps(report['counts'], indent=2))


if __name__ == '__main__':
    main()
