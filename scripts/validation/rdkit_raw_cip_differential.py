#!/usr/bin/env python3
"""Compare atom CIP labels on direct and RDKit-compatible SMILES reads."""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdCIPLabeler

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for index, line in enumerate(CORPUS.read_text().splitlines()):
        smiles = line.split()[0]
        reference = Chem.MolFromSmiles(smiles)
        if reference is None:
            rows.append({'index': index, 'smiles': smiles, 'error': 'RDKit parse failed'})
            continue
        try:
            rdCIPLabeler.AssignCIPLabels(reference)
            expected = {str(a.GetIdx()): a.GetProp('_CIPCode') for a in reference.GetAtoms()
                        if a.HasProp('_CIPCode')}
            molecule = chematic.from_smiles(smiles)

            def labels(mol):
                return {str(row['atom_idx']): row['descriptor'] for row in mol.cip_stereo()
                        if 'bond_idx' not in row and row['descriptor'] in ('R', 'S', 'r', 's')}

            rows.append({'index': index, 'smiles': smiles, 'rdkit': expected,
                         'raw': labels(molecule), 'parsed': labels(molecule.rdkit_parsed())})
        except Exception as exc:
            rows.append({'index': index, 'smiles': smiles,
                         'error': f'{type(exc).__name__}: {exc}'})
    output = {'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
              'python': platform.python_version(), 'platform': platform.platform(),
              'chematic_module': chematic.__file__, 'rdkit_module': rdkit.__file__,
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'rows': rows}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    print('rows', len(rows), 'errors', sum('error' in row for row in rows))
    for key in ('raw', 'parsed'):
        compared = [row for row in rows if 'error' not in row and (row['rdkit'] or row[key])]
        print(key, 'compared', len(compared), 'different',
              sum(row['rdkit'] != row[key] for row in compared))


if __name__ == '__main__':
    main()
