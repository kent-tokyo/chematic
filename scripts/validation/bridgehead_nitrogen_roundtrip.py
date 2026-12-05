#!/usr/bin/env python3
"""Compare bridgehead-N CIP and SMILES writers against RDKit on two enantiomers."""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import chematic
from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

SMILES = 'Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21'


def reference_label(text):
    molecule = Chem.MolFromSmiles(text)
    if molecule is None:
        raise ValueError('RDKit failed to parse')
    rdCIPLabeler.AssignCIPLabels(molecule)
    center = next(a for a in molecule.GetAtoms() if a.GetAtomMapNum() == 10)
    return center.GetProp('_CIPCode') if center.HasProp('_CIPCode') else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for label, smiles in [('S', SMILES), ('R', SMILES.replace('[N@@]', '[N@]'))]:
        ref = Chem.MolFromSmiles(smiles)
        for atom in ref.GetAtoms():
            atom.SetAtomMapNum(atom.GetIdx() + 1)
        spellings = list(dict.fromkeys(Chem.MolToRandomSmilesVect(ref, 64, randomSeed=981)))
        for text in spellings:
            try:
                source = Chem.MolFromSmiles(text)
                nitrogen_index = next(a.GetIdx() for a in source.GetAtoms() if a.GetAtomMapNum() == 10)
                expected = reference_label(text)
                if expected != label:
                    raise ValueError(f'unexpected RDKit source label: {expected}')
                mol = chematic.from_smiles(text)
                actual = {row['atom_idx']: row['descriptor'] for row in mol.cip_stereo()}.get(nitrogen_index)
                outputs = [('canonical', mol.smiles)] + [(str(seed), mol.random_smiles(seed)) for seed in range(1, 17)]
                outcomes = [{'kind': kind, 'smiles': written, 'rdkit': reference_label(written)}
                            for kind, written in outputs]
                rows.append({'source': text, 'expected': expected, 'chematic': actual, 'outputs': outcomes})
            except Exception as exc:
                rows.append({'source': text, 'expected': label,
                             'error': f'{type(exc).__name__}: {exc}'})
    result = {'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
              'python': platform.python_version(), 'platform': platform.platform(),
              'chematic_module': chematic.__file__,
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')
    ok = [row for row in rows if 'error' not in row]
    print('sources', len(rows), 'errors', len(rows)-len(ok),
          'cip mismatches', sum(row['expected'] != row['chematic'] for row in ok),
          'writer outputs', sum(len(row['outputs']) for row in ok),
          'writer mismatches', sum(out['rdkit'] != row['expected'] for row in ok for out in row['outputs']))


if __name__ == '__main__':
    main()
