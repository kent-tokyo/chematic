#!/usr/bin/env python3
"""Check native canonical SMILES stereo labels against RDKit by atom mapping."""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdCIPLabeler

CORPUS = Path(__file__).resolve().parents[2] / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def atom_labels(mol):
    rdCIPLabeler.AssignCIPLabels(mol)
    return {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for index, line in enumerate(CORPUS.read_text().splitlines()):
        smiles = line.split()[0]
        try:
            source = Chem.MolFromSmiles(smiles)
            if source is None:
                raise ValueError('RDKit input parse failed')
            expected = atom_labels(source)
            molecule = chematic.from_smiles(smiles)
            written, order = molecule.smiles_with_atom_order()
            other = Chem.MolFromSmiles(written)
            if other is None:
                raise ValueError('RDKit output parse failed')
            if len(order) != source.GetNumAtoms() or sorted(order) != list(range(len(order))):
                raise ValueError('invalid writer atom mapping')
            if any(other.GetAtomWithIdx(i).GetAtomicNum() != source.GetAtomWithIdx(original).GetAtomicNum()
                   for i, original in enumerate(order)):
                raise ValueError('mapped atomic numbers differ')
            source_edges = {tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
                            for bond in source.GetBonds()}
            output_edges = {tuple(sorted((order[bond.GetBeginAtomIdx()], order[bond.GetEndAtomIdx()])))
                            for bond in other.GetBonds()}
            if source_edges != output_edges:
                raise ValueError('mapped connectivity differs')
            actual = {order[index]: value for index, value in atom_labels(other).items()}
            rows.append({'index': index, 'smiles': smiles, 'output': written,
                         'order': order, 'expected': expected, 'actual': actual})
        except Exception as exc:
            rows.append({'index': index, 'smiles': smiles, 'error': f'{type(exc).__name__}: {exc}'})
    result = {'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
              'python': platform.python_version(), 'platform': platform.platform(),
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')
    print('recorded', len(rows), 'errors', sum('error' in row for row in rows),
          'different', sum(row.get('expected') != row.get('actual') for row in rows if 'error' not in row))


if __name__ == '__main__':
    main()
