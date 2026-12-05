#!/usr/bin/env python3
"""Compare plain ETDG between chematic and RDKit on a deterministic corpus sample."""
import argparse
import hashlib
import json
import platform
import random
import sys
from pathlib import Path

import chematic
import numpy as np
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def labels(mol):
    mol = Chem.Mol(mol)
    for obj in list(mol.GetAtoms()) + list(mol.GetBonds()):
        if obj.HasProp('_CIPCode'):
            obj.ClearProp('_CIPCode')
    rdCIPLabeler.AssignCIPLabels(mol)
    result = {f'a:{a.GetIdx()}': a.GetProp('_CIPCode') for a in mol.GetAtoms()
              if a.HasProp('_CIPCode')}
    for b in mol.GetBonds():
        if b.HasProp('_CIPCode'):
            i, j = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
            result[f'b:{i}:{j}'] = b.GetProp('_CIPCode')
    return result


def inferred(template, coords):
    mol = Chem.Mol(template)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, xyz in enumerate(coords):
        conf.SetAtomPosition(i, tuple(float(v) for v in xyz))
    mol.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    return labels(mol)


def stereo(expected, actual):
    return {'matched': sum(actual.get(k) == v for k, v in expected.items()),
            'inverted': [k for k, v in expected.items() if k in actual and actual[k] != v],
            'unassigned': [k for k in expected if k not in actual]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--sample', type=int, default=500)
    p.add_argument('--sample-seed', type=int, default=7)
    p.add_argument('--exclude-seed', type=int)
    args = p.parse_args()
    RDLogger.DisableLog('rdApp.*')
    lines = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    if args.exclude_seed is not None:
        excluded = set(random.Random(args.exclude_seed).sample(lines, args.sample))
        lines = [line for line in lines if line not in excluded]
    chosen = random.Random(args.sample_seed).sample(lines, args.sample)
    out = {'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
           'chematic': chematic.__version__, 'rdkit_module': Chem.__file__,
           'chematic_module': chematic.__file__, 'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
           'sample': args.sample, 'sample_seed': args.sample_seed, 'exclude_seed': args.exclude_seed,
           'embed_seed': 42, 'cases': [], 'excluded': []}
    for index, smiles in enumerate(chosen):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            out['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'parse_or_fragments'})
            continue
        mol = Chem.AddHs(mol)
        expected = labels(mol)
        p = AllChem.ETKDGv3()
        p.randomSeed = 42
        p.useBasicKnowledge = False
        if AllChem.EmbedMolecule(mol, p) != 0:
            out['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'rdkit_embed'})
            continue
        ref = np.asarray(mol.GetConformer().GetPositions())
        row = {'index': index, 'smiles': smiles, 'expected_stereo': expected,
               'rdkit_stereo': stereo(expected, inferred(mol, ref))}
        try:
            cmol = chematic.from_smiles(smiles).add_hydrogens()
            if [a[1] for a in cmol.atom_table] != [a.GetAtomicNum() for a in mol.GetAtoms()]:
                raise ValueError('atom identities differ')
            edges = sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds())
            if edges != sorted(tuple(sorted((b[0], b[1]))) for b in cmol.bond_table):
                raise ValueError('connectivity differs')
            trial = np.asarray(cmol.rdkit_embed(random_seed=42, use_exp_torsion_angle_prefs=True,
                                                use_basic_knowledge=False))
            if trial.shape != ref.shape or not np.isfinite(trial).all():
                raise ValueError('invalid coordinates')
            heavy = np.array([a.GetAtomicNum() > 1 for a in mol.GetAtoms()])
            a, b = trial[heavy], ref[heavy]
            a, b = a - a.mean(axis=0), b - b.mean(axis=0)
            u, _, vt = np.linalg.svd(a.T @ b)
            correction = np.diag([1., 1., -1. if np.linalg.det(u @ vt) < 0 else 1.])
            row.update(max_unaligned_delta_A=float(np.max(np.abs(trial - ref))),
                       rmsd_heavy_fixed_A=float(np.sqrt(np.mean(np.sum((a @ u @ correction @ vt - b) ** 2, axis=1)))),
                       chematic_stereo=stereo(expected, inferred(mol, trial)))
        except Exception as exc:
            row['error'] = f'{type(exc).__name__}: {exc}'
        out['cases'].append(row)
    args.output.write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
    print(f"{len(out['cases'])} RDKit successes, {len(out['excluded'])} exclusions, "
          f"{sum('error' in row for row in out['cases'])} chematic errors")


if __name__ == '__main__':
    main()
