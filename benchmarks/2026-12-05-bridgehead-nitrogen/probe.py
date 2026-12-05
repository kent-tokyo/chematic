#!/usr/bin/env python3
"""Reproduce the declared bridgehead-N CIP and 3D-oracle discrepancy."""
import hashlib
import json
import platform
import sys
from collections import Counter
from pathlib import Path

import chematic
import numpy as np
import rdkit
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler

SMILES = 'Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def cip(mol, index):
    rdCIPLabeler.AssignCIPLabels(mol)
    atom = mol.GetAtomWithIdx(index)
    return atom.GetProp('_CIPCode') if atom.HasProp('_CIPCode') else None


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: probe.py output.json')
    mol = Chem.MolFromSmiles(SMILES)
    original_nitrogen = cip(mol, 9)
    mapped = Chem.Mol(mol)
    for atom in mapped.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    spellings = list(dict.fromkeys(Chem.MolToRandomSmilesVect(mapped, 64, randomSeed=981)))
    rows = []
    for text in spellings:
        ref = Chem.MolFromSmiles(text)
        idx = next(a.GetIdx() for a in ref.GetAtoms() if a.GetAtomMapNum() == 10)
        reference = cip(ref, idx)
        actual = {x['atom_idx']: x['descriptor'] for x in chematic.from_smiles(text).cip_stereo()}.get(idx)
        rows.append({'smiles': text, 'nitrogen_index': idx, 'rdkit': reference, 'chematic': actual})
    writer = []
    source = chematic.from_smiles(SMILES)
    for seed in range(1, 8):
        text = source.random_smiles(seed)
        ref = Chem.MolFromSmiles(text)
        rdCIPLabeler.AssignCIPLabels(ref)
        nitrogen_labels = [(a.GetIdx(), a.GetProp('_CIPCode')) for a in ref.GetAtoms()
                           if a.GetAtomicNum() == 7 and a.HasProp('_CIPCode')]
        writer.append({'seed': seed, 'smiles': text, 'rdkit_nitrogen_labels': nitrogen_labels})
    explicit = Chem.AddHs(Chem.Mol(mol))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    assert AllChem.EmbedMolecule(explicit, params) == 0
    coords = explicit.GetConformer().GetPositions()
    inferred = Chem.Mol(explicit)
    Chem.AssignStereochemistryFrom3D(inferred, replaceExistingTags=True)
    inferred_nitrogen = cip(inferred, 9)
    diagnostics = source.add_hydrogens().stereo_3d_diagnostics(coords.tolist())
    extension = next(Path(chematic.__file__).parent.glob('*.so'))
    result = {'platform': platform.platform(), 'python': platform.python_version(),
              'rdkit': rdBase.rdkitVersion, 'chematic': chematic.__version__,
              'rdkit_module': rdkit.__file__, 'chematic_module': chematic.__file__,
              'chematic_extension_sha256': digest(extension), 'script_sha256': digest(__file__),
              'source_smiles': SMILES, 'rdkit_original_nitrogen_cip': original_nitrogen,
              'chematic_original_cip': source.cip_stereo(),
              'rdkit_3d_nitrogen_cip': inferred_nitrogen, 'chematic_3d_diagnostics': diagnostics,
              'mapped_random_seed': 981, 'mapped_random_count': len(rows), 'mapped_random_rows': rows,
              'chematic_random_rows': writer}
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('source N CIP', original_nitrogen, 'RDKit 3D N CIP', inferred_nitrogen)
    print('mapped spellings chematic labels', dict(Counter(row['chematic'] for row in rows)))
    print('writer RDKit N labels', {row['seed']: row['rdkit_nitrogen_labels'] for row in writer})
    print('3D diagnostics', diagnostics)


if __name__ == '__main__':
    main()
