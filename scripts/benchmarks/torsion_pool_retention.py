#!/usr/bin/env python3
"""Compare two torsion pool sizes on a fixed previously used molecule set."""
import argparse
import hashlib
import json
import math
import os
import platform
import statistics
import sys
import time
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'validation/results/etkdg-torsion-search-chembl-hash12-23-two-pass-2026-10-24.json'
TARGET = 'COc1cc2nc(N3CCN(S(=O)(=O)c4cccs4)CC3)nc(N)c2cc1OC'


def labels(mol):
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        if atom.HasProp('_CIPCode'):
            atom.ClearProp('_CIPCode')
    for bond in copy.GetBonds():
        if bond.HasProp('_CIPCode'):
            bond.ClearProp('_CIPCode')
    rdCIPLabeler.AssignCIPLabels(copy)
    out = {f'a:{a.GetIdx()}': a.GetProp('_CIPCode') for a in copy.GetAtoms() if a.HasProp('_CIPCode')}
    for bond in copy.GetBonds():
        if bond.HasProp('_CIPCode'):
            i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            out[f'b:{i}:{j}'] = bond.GetProp('_CIPCode')
    return out


def score(mol, row):
    status, energy, coords = row
    ref = Chem.Mol(mol)
    ref.RemoveAllConformers()
    conf = Chem.Conformer(ref.GetNumAtoms())
    conf.Set3D(True)
    for i, pos in enumerate(coords):
        conf.SetAtomPosition(i, pos)
    ref.AddConformer(conf, assignId=True)
    field = AllChem.MMFFGetMoleculeForceField(ref, AllChem.MMFFGetMoleculeProperties(ref), nonBondedThresh=100)
    energy_ref = field.CalcEnergy()
    actual = Chem.Mol(ref)
    Chem.AssignStereochemistryFrom3D(actual, replaceExistingTags=True)
    expected = labels(mol)
    measured = labels(actual)
    return {'status': status, 'energy': energy, 'rdkit_energy': energy_ref,
            'specified_stereo': len(expected),
            'stereo_mismatches': [k for k, v in expected.items() if measured.get(k) != v]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--repeat', type=int, default=3)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error('--repeat must be positive')
    RDLogger.DisableLog('rdApp.*')
    records = [{'name': row['name'], 'smiles': row['smiles']} for row in json.loads(SOURCE.read_text())['rows']]
    records.append({'name': 'tier_b_0022', 'smiles': TARGET})
    for record in records:
        try:
            smiles = record['smiles']
            mol = chematic.from_smiles(smiles).add_hydrogens()
            ref = Chem.AddHs(Chem.MolFromSmiles(smiles))
            if [a[1] for a in mol.atom_table] != [a.GetAtomicNum() for a in ref.GetAtoms()]:
                raise ValueError('atom identity mismatch')
            if sorted(tuple(sorted(b[:2])) for b in mol.bond_table) != sorted(
                    tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in ref.GetBonds()):
                raise ValueError('connectivity mismatch')
            record['arms'] = {}
            for n in (20, 40):
                elapsed, minima, bests = [], [], []
                for _ in range(args.repeat):
                    start = time.perf_counter()
                    rows = mol.etkdg_embed_multiple_confs_mmff_torsion_search(20, candidate_confs=n,
                                                                           random_seed=42, max_mmff_iters=200)
                    elapsed.append(time.perf_counter() - start)
                    finite = [row for row in rows if math.isfinite(row[1])]
                    if not finite:
                        raise ValueError(f'no finite energy for pool {n}')
                    best = min(finite, key=lambda row: row[1])
                    minima.append(best[1])
                    bests.append(best)
                record['arms'][str(n)] = {'median_seconds': statistics.median(elapsed),
                                           'samples_seconds': elapsed, 'minima': minima,
                                           'best': score(ref, bests[-1]), 'returned': len(rows),
                                           'converged': sum(row[0] == 0 for row in rows)}
        except Exception as exc:
            record['error'] = f'{type(exc).__name__}: {exc}'
        print(record['name'], 'error' if 'error' in record else 'ok', flush=True)
    result = {'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
              'chematic': chematic.__version__, 'module': chematic.__file__,
              'source_sha256': hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
              'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS'), 'repetitions': args.repeat,
              'seed': 42, 'max_mmff_iters': 200, 'cases': records}
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
