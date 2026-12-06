#!/usr/bin/env python3
"""Compare named Open Babel SMILES outputs against each other and the input."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase

CORPUS_SHA256 = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'


def read(path):
    result = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) != 2 or not fields[1].startswith('row_'):
            raise ValueError('unexpected Open Babel output row')
        index = int(fields[1][4:])
        if index in result:
            raise ValueError(f'duplicate output row {index}')
        mol = Chem.MolFromSmiles(fields[0])
        result[index] = Chem.MolToSmiles(mol) if mol is not None else None
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('corpus', type=Path)
    p.add_argument('baseline', type=Path)
    p.add_argument('candidate', type=Path)
    p.add_argument('baseline_manifest', type=Path)
    p.add_argument('candidate_manifest', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    raw = args.corpus.read_bytes()
    old_manifest = json.loads(args.baseline_manifest.read_text())
    new_manifest = json.loads(args.candidate_manifest.read_text())
    if (hashlib.sha256(raw).hexdigest() != CORPUS_SHA256
            or any(m['corpus_sha256'] != CORPUS_SHA256 for m in (old_manifest, new_manifest))):
        p.error('unexpected corpus')
    if old_manifest['rejected'] or new_manifest['rejected']:
        p.error('export manifest includes failures')
    if (old_manifest['indices'] != new_manifest['indices']
            or old_manifest['rdkit'] != new_manifest['rdkit']
            or old_manifest['rdkit'] != rdBase.rdkitVersion):
        p.error('exported inputs or RDKit versions differ')
    RDLogger.DisableLog('rdApp.*')
    before, after = read(args.baseline), read(args.candidate)
    if set(before) != set(after) or set(before) != set(old_manifest['indices']):
        p.error('missing or extra Open Babel outputs')
    inputs = raw.decode('utf8').splitlines()
    counts, rows = Counter(), []
    for index in sorted(before):
        source = Chem.MolFromSmiles(inputs[index])
        if source is None:
            raise ValueError(f'RDKit input parse failed: row {index}')
        expected = Chem.MolToSmiles(source)
        old, new = before[index], after[index]
        counts['rows'] += 1
        counts['old_unparseable'] += old is None
        counts['new_unparseable'] += new is None
        counts['old_exact'] += old is not None and old == expected
        counts['new_exact'] += new is not None and new == expected
        expected_noniso = Chem.MolToSmiles(source, isomericSmiles=False)
        for label, smiles in (('old', old), ('new', new)):
            mol = Chem.MolFromSmiles(smiles) if smiles is not None else None
            counts[f'{label}_nonisomeric_equal'] += (
                mol is not None and Chem.MolToSmiles(mol, isomericSmiles=False) == expected_noniso
            )
        counts['unchanged'] += old == new
        counts['regressed'] += old == expected and new != expected
        counts['improved'] += old != expected and new == expected
        rows.append({'index': index, 'expected': expected, 'old': old, 'new': new})
    result = {'corpus_sha256': CORPUS_SHA256, 'rdkit': rdBase.rdkitVersion,
              'baseline_extension_sha256': old_manifest['extension_sha256'],
              'candidate_extension_sha256': new_manifest['extension_sha256'],
              'baseline_mol2_sha256': old_manifest['mol2_sha256'],
              'candidate_mol2_sha256': new_manifest['mol2_sha256'],
              'baseline_smiles_sha256': hashlib.sha256(args.baseline.read_bytes()).hexdigest(),
              'candidate_smiles_sha256': hashlib.sha256(args.candidate.read_bytes()).hexdigest(),
              'counts': dict(counts), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
