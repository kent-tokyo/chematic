#!/usr/bin/env python3
"""Compare seeded wheel embeddings, fixed-atom Kabsch RMSD and 3D stereo.

Both packages must be installed in the interpreter. The molecular graph and
stereo oracle are RDKit; RMSDs use proper rotations, with fixed indices or
heavy-atom graph automorphisms as described in the benchmark report.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import platform
import random
import sys
from pathlib import Path

import numpy as np
import rdkit
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler, rdMolAlign
import chematic

ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def sample_corpus(lines, size, seed, exclude_seed=None):
    if type(size) is not int or size <= 0:
        raise ValueError('sample size must be a positive integer')
    if size > len(lines):
        raise ValueError('requested sample exceeds available rows')
    if exclude_seed is not None:
        excluded = set(random.Random(exclude_seed).sample(lines, min(size, len(lines))))
        lines = [line for line in lines if line not in excluded]
    if size > len(lines):
        raise ValueError('requested disjoint sample exceeds available rows')
    return random.Random(seed).sample(lines, size)


def coordinate_array(coords, expected_count=None):
    """Require a nonempty finite N×3 numeric coordinate array."""
    raw = np.asarray(coords)
    if raw.ndim != 2 or raw.shape[1] != 3 or raw.shape[0] == 0:
        raise ValueError('coordinates must have shape (N, 3), N > 0')
    if raw.dtype.kind not in 'iuf':
        raise ValueError('coordinates must contain real numeric values')
    if expected_count is not None and raw.shape[0] != expected_count:
        raise ValueError('coordinate count differs from atom count')
    result = np.asarray(raw, dtype=float)
    if not np.isfinite(result).all():
        raise ValueError('coordinates must be finite')
    return result


def rmsd(reference, trial):
    """Fixed-index RMSD after optimal translation and proper rotation."""
    a = coordinate_array(trial)
    b = coordinate_array(reference, len(a))
    try:
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            a = a - a.mean(axis=0)
            b = b - b.mean(axis=0)
            u, _, vt = np.linalg.svd(a.T @ b)
            flip = np.eye(3)
            flip[2, 2] = -1.0 if np.linalg.det(u @ vt) < 0 else 1.0
            value = float(np.sqrt(np.mean(np.sum((a @ u @ flip @ vt - b) ** 2, axis=1))))
    except (FloatingPointError, np.linalg.LinAlgError) as exc:
        raise ValueError('cannot compute finite aligned RMSD') from exc
    if not np.isfinite(value):
        raise ValueError('cannot compute finite aligned RMSD')
    return value



def symmetry_rmsd(mol, reference, trial, max_matches=10000):
    """Heavy-atom graph automorphisms, with stereochemistry and proper rotation.

    If enumeration reaches the bound, the reported minimum is an upper bound.
    The query uses exact bond orders and does not add resonance equivalence.
    """
    heavy_mol = Chem.RemoveHs(mol)
    if any(a.GetAtomicNum() == 1 for a in heavy_mol.GetAtoms()):
        raise ValueError('explicit hydrogen remains after RemoveHs')
    n = heavy_mol.GetNumAtoms()
    if type(max_matches) is not int or not 1 <= max_matches < 2_147_483_647:
        raise ValueError('invalid automorphism limit')
    reference = coordinate_array(reference, n)
    trial = coordinate_array(trial, n)
    matches = list(heavy_mol.GetSubstructMatches(
        heavy_mol, uniquify=False, useChirality=True, maxMatches=max_matches + 1))
    truncated = len(matches) > max_matches
    def preserves_labels(match):
        for atom in heavy_mol.GetAtoms():
            other = heavy_mol.GetAtomWithIdx(match[atom.GetIdx()])
            def signature(a):
                return (a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge(),
                        a.GetNumRadicalElectrons(), a.GetIsAromatic(),
                        a.GetTotalNumHs(includeNeighbors=True))
            if signature(atom) != signature(other):
                return False
        for bond in heavy_mol.GetBonds():
            begin, end = match[bond.GetBeginAtomIdx()], match[bond.GetEndAtomIdx()]
            other = heavy_mol.GetBondBetweenAtoms(begin, end)
            if other is None or (bond.GetBondType(), bond.GetIsAromatic()) != (
                    other.GetBondType(), other.GetIsAromatic()):
                return False
            if bond.GetBondType() == Chem.BondType.DATIVE and other.GetBeginAtomIdx() != begin:
                return False
        return True
    matches = [match for match in matches[:max_matches] if preserves_labels(match)]
    identity = tuple(range(n))
    if identity not in matches:
        if len(matches) >= max_matches:
            matches.pop()
            truncated = True
        matches.append(identity)
    maps = [list(enumerate(match)) for match in matches]
    def with_coords(coords):
        copy = Chem.Mol(heavy_mol)
        copy.RemoveAllConformers()
        conf = Chem.Conformer(n)
        for i, xyz in enumerate(coords):
            conf.SetAtomPosition(i, tuple(float(v) for v in xyz))
        copy.AddConformer(conf, assignId=True)
        return copy
    value = rdMolAlign.GetBestRMS(with_coords(trial), with_coords(reference),
                                  map=maps, numThreads=1)
    if not np.isfinite(value) or value < 0:
        raise ValueError('cannot compute finite symmetry RMSD')
    return float(value), len(matches), truncated

def labels(mol):
    """CIP-labeled atom and double-bond stereo, keyed by RDKit indices."""
    m = Chem.Mol(mol)
    for a in m.GetAtoms():
        if a.HasProp('_CIPCode'):
            a.ClearProp('_CIPCode')
    for b in m.GetBonds():
        if b.HasProp('_CIPCode'):
            b.ClearProp('_CIPCode')
    rdCIPLabeler.AssignCIPLabels(m)
    out = {}
    for atom in m.GetAtoms():
        if atom.HasProp('_CIPCode'):
            out[f'a:{atom.GetIdx()}'] = atom.GetProp('_CIPCode')
    for bond in m.GetBonds():
        if bond.HasProp('_CIPCode'):
            i, j = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            out[f'b:{i}:{j}'] = bond.GetProp('_CIPCode')
    return out


def inferred_labels(template, coords):
    coords = coordinate_array(coords, template.GetNumAtoms())
    m = Chem.Mol(template)
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    conf.Set3D(True)
    for i, xyz in enumerate(coords):
        conf.SetAtomPosition(i, tuple(float(v) for v in xyz))
    m.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(m, replaceExistingTags=True)
    return labels(m)


def compare_labels(expected, actual):
    return {
        'specified': len(expected),
        'matched': sum(actual.get(k) == v for k, v in expected.items()),
        'inverted': [k for k, v in expected.items() if k in actual and actual[k] != v],
        'unassigned': [k for k in expected if k not in actual],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--sample', type=int, default=500)
    parser.add_argument('--sample-seed', type=int, default=7)
    parser.add_argument('--exclude-sample-seed', type=int)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    lines = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    sample = sample_corpus(lines, args.sample, args.sample_seed, args.exclude_sample_seed)
    result = {'python': sys.version, 'platform': platform.platform(),
              'rdkit': rdBase.rdkitVersion, 'chematic': chematic.__version__,
              'rdkit_module': rdkit.__file__, 'chematic_module': chematic.__file__,
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'sample_seed': args.sample_seed, 'exclude_sample_seed': args.exclude_sample_seed,
              'embed_seed': 42, 'sample_size': len(sample),
              'symmetry_max_matches': 10000,
              'cases': [], 'excluded': []}
    for index, smiles in enumerate(sample):
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                result['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'parse'})
                continue
            if len(Chem.GetMolFrags(mol)) != 1:
                result['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'fragments'})
                continue
            mol = Chem.AddHs(mol)
            expected = labels(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 42
            if AllChem.EmbedMolecule(mol, params) != 0:
                result['excluded'].append({'index': index, 'smiles': smiles, 'reason': 'rdkit_embed'})
                continue
            ref = np.asarray(mol.GetConformer().GetPositions())
            row = {'index': index, 'smiles': smiles, 'expected_stereo': expected,
                   'rdkit_stereo': compare_labels(expected, inferred_labels(mol, ref))}
            try:
                cmol = chematic.from_smiles(smiles).add_hydrogens()
                atomic_numbers = [atom[1] for atom in cmol.atom_table]
                if atomic_numbers != [atom.GetAtomicNum() for atom in mol.GetAtoms()]:
                    raise ValueError('atom identities differ at corresponding indices')
                edges = sorted(tuple(sorted((bond[0], bond[1]))) for bond in cmol.bond_table)
                ref_edges = sorted(tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
                                   for bond in mol.GetBonds())
                if edges != ref_edges:
                    raise ValueError('connectivity differs at corresponding indices')
                trial = np.asarray(cmol.rdkit_embed(random_seed=42))
                if trial.shape != ref.shape or not np.isfinite(trial).all():
                    raise ValueError(f'invalid coordinate shape or values: {trial.shape}')
                heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
                symmetry, mappings, truncated = symmetry_rmsd(mol, ref[heavy], trial[heavy])
                row.update(status='ok', max_unaligned_delta_A=float(np.max(np.abs(ref-trial))),
                           rmsd_heavy_symmetry_A=symmetry, symmetry_mappings=mappings,
                           symmetry_mappings_truncated=truncated,
                           rmsd_all_A=rmsd(ref, trial), rmsd_heavy_A=rmsd(ref[heavy], trial[heavy]),
                           chematic_stereo=compare_labels(expected, inferred_labels(mol, trial)))
            except Exception as exc:
                row.update(status='error', error=f'{type(exc).__name__}: {exc}')
            result['cases'].append(row)
        except Exception as exc:
            result['excluded'].append({'index': index, 'smiles': smiles,
                                       'reason': f'oracle_error: {type(exc).__name__}: {exc}'})
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')
    ok = [r for r in result['cases'] if r['status'] == 'ok']
    print('cases', len(result['cases']), 'ok', len(ok), 'excluded', len(result['excluded']))
    for name in ('rdkit_stereo', 'chematic_stereo'):
        group = [r[name] for r in ok]
        print(name, 'specified', sum(x['specified'] for x in group),
              'inverted', sum(len(x['inverted']) for x in group),
              'unassigned', sum(len(x['unassigned']) for x in group))
    if ok:
        for key in ('rmsd_heavy_A', 'rmsd_heavy_symmetry_A', 'rmsd_all_A'):
            vals = [r[key] for r in ok]
            print(key, 'median/p95/max', *(float(x) for x in np.percentile(vals, [50, 95, 100])))


if __name__ == '__main__':
    main()
