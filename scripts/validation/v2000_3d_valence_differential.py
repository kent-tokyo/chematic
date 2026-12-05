#!/usr/bin/env python3
"""Check RDKit-generated 3D V2000 inputs through chematic's conversion hub.

Run once per installed chematic wheel; compare per-case results and source
hashes between runs. This fixed sample is not a general stereo or CTfile test.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import platform
import random
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'
ION = ROOT / 'crates/chematic-mol/tests/data/mdff-openbabel-ions-integer.sdf'


def snapshot(text):
    m = Chem.MolFromMolBlock(text.split('$$$$', 1)[0], sanitize=True,
                             removeHs=False, strictParsing=False)
    if m is None:
        raise ValueError('RDKit could not parse CTfile')
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope(),
              a.GetNumImplicitHs() + a.GetNumExplicitHs()) for a in m.GetAtoms()]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()))
                   for b in m.GetBonds())
    return atoms, bonds, Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    RDLogger.DisableLog('rdApp.*')
    sample = random.Random(7).sample(CORPUS.read_text().splitlines(), 200)
    inputs = [('ion_fixture', ION.read_text())]
    excluded = []
    for i, smiles in enumerate(sample):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            excluded.append({'index': i, 'smiles': smiles, 'reason': 'parse_or_fragments'})
            continue
        mol = Chem.AddHs(mol)
        if mol.GetNumAtoms() > 120:
            excluded.append({'index': i, 'smiles': smiles, 'reason': 'atom_limit'})
            continue
        options = AllChem.ETKDGv3()
        options.randomSeed = 42
        if AllChem.EmbedMolecule(mol, options) != 0:
            excluded.append({'index': i, 'smiles': smiles, 'reason': 'rdkit_embed'})
            continue
        inputs.append((str(i), Chem.MolToMolBlock(mol)))
    rows = []
    for index, block in inputs:
        row = {'id': index, 'source_sha256': hashlib.sha256(block.encode()).hexdigest()}
        try:
            old_atoms, old_bonds, old_smiles = snapshot(block)
            new_atoms, new_bonds, new_smiles = snapshot(chematic.convert(block, 'sdf', 'sdf'))
            row.update(atom_count_equal=len(old_atoms) == len(new_atoms),
                       atom_differences=[{'atom': i, 'source': a, 'output': b}
                                         for i, (a, b) in enumerate(zip(old_atoms, new_atoms)) if a != b],
                       bonds_equal=old_bonds == new_bonds,
                       isomeric_smiles_equal=old_smiles == new_smiles,
                       source_smiles=old_smiles, output_smiles=new_smiles)
        except Exception as exc:
            row['error'] = f'{type(exc).__name__}: {exc}'
        rows.append(row)
    result = {'python': sys.version, 'platform': platform.platform(),
              'chematic': chematic.__version__, 'chematic_module': chematic.__file__,
              'rdkit': rdBase.rdkitVersion,
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'sample_seed': 7, 'embed_seed': 42, 'excluded': excluded, 'cases': rows}
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    ok = [r for r in rows if 'error' not in r]
    print('cases', len(rows), 'errors', len(rows) - len(ok),
          'atom mismatches', sum(not r['atom_count_equal'] or bool(r['atom_differences']) for r in ok),
          'bond mismatches', sum(not r['bonds_equal'] for r in ok),
          'isomeric SMILES mismatches', sum(not r['isomeric_smiles_equal'] for r in ok))


if __name__ == '__main__':
    main()
