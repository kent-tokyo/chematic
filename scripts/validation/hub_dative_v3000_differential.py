#!/usr/bin/env python3
"""Check hub V3000 dative bonds with RDKit and Open Babel.

Requires chematic, RDKit and Open Babel. This tests only the three small
examples below, not haptic attachments or arbitrary organometallic chemistry.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase

CASES = ('[NH3]->[Pt]', '[Pt]<-[15NH3]', '[15NH3]->[Pt+2]')


def read(text):
    mol = Chem.MolFromMolBlock(text.split('$$$$', 1)[0], removeHs=False,
                               sanitize=True, strictParsing=False)
    if mol is None:
        raise ValueError('RDKit could not parse output')
    return {'smiles': Chem.MolToSmiles(mol, isomericSmiles=True),
            'atoms': [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope()) for a in mol.GetAtoms()],
            'bonds': [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType())) for b in mol.GetBonds()],
            'is_3d': mol.GetConformer().Is3D()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--obabel', default='obabel')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    version = subprocess.check_output([args.obabel, '-V'], text=True).strip()
    rows = []
    for smiles in CASES:
        mol = Chem.MolFromSmiles(smiles)
        for dimension in ('2D', '3D'):
            if dimension == '2D':
                source, source_format = smiles, 'smi'
            else:
                mol3 = Chem.Mol(mol)
                conformer = Chem.Conformer(mol3.GetNumAtoms())
                conformer.Set3D(True)
                conformer.SetAtomPosition(0, (0., 0., 0.))
                conformer.SetAtomPosition(1, (2., 0., 0.5))
                mol3.AddConformer(conformer)
                source, source_format = Chem.MolToMolBlock(mol3, forceV3000=True), 'sdf'
            output = chematic.convert(source, source_format, 'sdf')
            process = subprocess.run([args.obabel, '-isdf', '-osdf'], input=output, text=True,
                                     capture_output=True, check=True)
            if not process.stdout.strip():
                raise ValueError(f'Open Babel produced no molecule: {process.stderr.strip()}')
            rows.append({'input': smiles, 'dimension': dimension,
                         'source_sha256': hashlib.sha256(source.encode()).hexdigest(),
                         'hub_v3000': 'V3000' in output,
                         'rdkit': read(output), 'openbabel_then_rdkit': read(process.stdout),
                         'openbabel_stderr': process.stderr.strip()})
    result = {'python': sys.version, 'platform': platform.platform(),
              'chematic': chematic.__version__, 'chematic_module': chematic.__file__,
              'rdkit': rdBase.rdkitVersion, 'openbabel': version, 'cases': rows}
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print('cases', len(rows), 'V3000', sum(r['hub_v3000'] for r in rows))


if __name__ == '__main__':
    main()
