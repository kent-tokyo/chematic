#!/usr/bin/env python3
"""Paired exposed-PDB screen of RDKit, compact and compact-with-fill."""
import argparse
import gzip
import hashlib
import json
import math
import os
import platform
import sys
import time
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdMolAlign

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'benchmarks'))
from platinum_stereo_strict import stereo_violations_strict  # noqa: E402
import platinum_stereo_strict  # noqa: E402

ARMS = ('rdkit', 'primary', 'fill')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify_indexed_graph(cm, rm):
    atoms_c = [(a[1], a[2]) for a in cm.atom_table]
    atoms_r = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in rm.GetAtoms()]
    bonds_c = sorted((min(a, b), max(a, b), order) for a, b, order, _ in cm.bond_table)
    bonds_r = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                      str(b.GetBondType())) for b in rm.GetBonds())
    return atoms_c == atoms_r and bonds_c == bonds_r and not any(a.GetIsotope() for a in rm.GetAtoms())


def rdkit_ensemble(mol, seed):
    mol = Chem.Mol(mol)
    opts = AllChem.ETKDGv3()
    opts.randomSeed, opts.numThreads = seed, 1
    ids = list(AllChem.EmbedMultipleConfs(mol, 50, opts))
    if not AllChem.MMFFHasAllMoleculeParams(mol):
        raise ValueError('MMFF94 parameters unavailable')
    result = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500, numThreads=1)
    heavy = Chem.RemoveHs(mol)
    order = sorted((i for i, (_, energy) in enumerate(result) if math.isfinite(energy)),
                   key=lambda i: (result[i][0] != 0, result[i][1], i))
    keep = []
    for i in order:
        if all(rdMolAlign.GetBestAlignmentTransform(heavy, heavy, prbCid=ids[i], refCid=ids[j],
               maxMatches=1000, symmetrizeConjugatedTerminalGroups=True)[0] >= 1.0 for j in keep):
            keep.append(i)
            if len(keep) == 10:
                break
    return {'force_field': 'MMFF94', 'embedded': len(ids), 'conformers': [
        {'candidate_index': i, 'coordinates': mol.GetConformer(ids[i]).GetPositions().tolist(),
         'converged': result[i][0] == 0, 'energy': result[i][1]} for i in keep]}


def contact_pairs(mol, coords):
    distances, table = Chem.GetDistanceMatrix(mol), Chem.GetPeriodicTable()
    pairs = []
    for i in range(mol.GetNumAtoms()):
        if mol.GetAtomWithIdx(i).GetAtomicNum() <= 1:
            continue
        for j in range(i):
            if mol.GetAtomWithIdx(j).GetAtomicNum() <= 1 or distances[i, j] < 4:
                continue
            cutoff = 0.6 * (table.GetRvdw(mol.GetAtomWithIdx(i).GetAtomicNum()) +
                            table.GetRvdw(mol.GetAtomWithIdx(j).GetAtomicNum()))
            distance = math.dist(coords[i], coords[j])
            if distance < cutoff:
                pairs.append({'atoms': [j, i], 'distance': distance, 'cutoff': cutoff})
    return pairs


def evaluate(ref, heavy, ensemble):
    confs = ensemble['conformers']
    points = [c['coordinates'][:heavy.GetNumAtoms()] for c in confs]
    stereo = stereo_violations_strict(heavy, points)
    out = []
    for conf, coords, info in zip(confs, points, stereo):
        copy = Chem.Mol(heavy)
        c = Chem.Conformer(copy.GetNumAtoms())
        for i, point in enumerate(coords):
            c.SetAtomPosition(i, point)
        copy.AddConformer(c)
        out.append({'candidate_index': conf['candidate_index'], 'converged': conf['converged'],
                    'energy': conf['energy'], 'coordinates': conf['coordinates'],
                    'crystal_rms': rdMolAlign.GetBestRMS(copy, ref, maxMatches=2000),
                    'stereo': info, 'close_heavy_pairs': contact_pairs(heavy, coords)})
    return out


def run_case(ref, seed, ordinal):
    name, smiles = ref.GetProp('_Name'), ref.GetProp('smiles')
    row = {'name': name, 'smiles': smiles, 'seed': seed}
    stage = 'parse_and_graph'
    completed = []
    try:
        heavy = Chem.MolFromSmiles(smiles)
        rm, cm = Chem.AddHs(heavy), chematic.from_smiles(smiles).add_hydrogens()
        if not verify_indexed_graph(cm, rm):
            raise ValueError('indexed atom/charge/bond mismatch or isotope')
        declared_atoms = [a.GetIdx() for a in heavy.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
        declared_bonds = [b.GetIdx() for b in heavy.GetBonds() if b.GetStereo() in (
            Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)]
        order = list(ARMS[ordinal % len(ARMS):] + ARMS[:ordinal % len(ARMS)])
        outcomes = {}
        for arm in order:
            stage = arm
            start = time.perf_counter()
            if arm == 'rdkit':
                result = rdkit_ensemble(rm, seed)
            elif arm == 'primary':
                result = cm.compact_conformer_ensemble(10, candidates=50, rms_threshold=1.0,
                                                       random_seed=seed, max_iters=500)
            else:
                result = cm.compact_conformer_ensemble_with_fill(10, candidates=50, rms_threshold=1.0,
                           fill_rms_threshold=0.5, random_seed=seed, max_iters=500)
            elapsed = time.perf_counter() - start
            outcomes[arm] = {'seconds': elapsed, 'result': result}
            completed.append(arm)
        stage = 'result_validation'
        if any(outcomes[arm]['result']['force_field'] != 'MMFF94' for arm in ARMS):
            raise ValueError('arms did not all use MMFF94')
        primary, fill = outcomes['primary']['result'], outcomes['fill']['result']
        count = fill['primary_count']
        if count != len(primary['conformers']) or fill['conformers'][:count] != primary['conformers']:
            raise ValueError('fill did not preserve the exact primary prefix')
        row.update({'outcome': 'ok', 'order': order, 'declared_atoms': declared_atoms,
                    'declared_bonds': declared_bonds, 'arms': {}})
        for arm in ARMS:
            stage = 'score_' + arm
            result = outcomes[arm]['result']
            row['arms'][arm] = {'seconds': outcomes[arm]['seconds'], 'force_field': result['force_field'],
                                'embedded': result['embedded'], 'primary_count': result.get('primary_count'),
                                'conformers': evaluate(ref, heavy, result)}
    except Exception as exc:
        row.update({'outcome': 'error', 'stage': stage, 'completed_arms': completed,
                    'error': f'{type(exc).__name__}: {exc}'})
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('sdf', type=Path, help='gzip-compressed SDF')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if rdBase.rdkitVersion != '2026.09.3' or chematic.__version__ != '1.3.0':
        parser.error('requires RDKit 2026.09.3 and a source-built chematic 1.3.0 wheel')
    if any(os.environ.get(k) != '1' for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')):
        parser.error('set RAYON_NUM_THREADS, OMP_NUM_THREADS and OPENBLAS_NUM_THREADS to 1')
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(args.sdf, 'rb') as f:
        refs = list(Chem.ForwardSDMolSupplier(f))
    if not refs or any(r is None for r in refs) or len({r.GetProp('_Name') for r in refs}) != len(refs):
        parser.error('input must contain unique, readable molecules')
    extension = next(Path(chematic.__file__).parent.glob('*.so'))
    # Warm each API before timing; scoring and parsing are outside arm timings.
    warm_c = chematic.from_smiles('CCO').add_hydrogens()
    warm_r = Chem.AddHs(Chem.MolFromSmiles('CCO'))
    warm_c.compact_conformer_ensemble(1, candidates=2, random_seed=42, max_iters=10)
    warm_c.compact_conformer_ensemble_with_fill(1, candidates=2, random_seed=42, max_iters=10)
    rdkit_ensemble(warm_r, 42)
    meta = {'record': 'metadata', 'inputs': len(refs), 'seeds': [42, 43], 'script_sha256': sha(__file__),
            'sdf_sha256': sha(args.sdf), 'verifier_sha256': sha(platinum_stereo_strict.__file__),
            'extension_sha256': sha(extension), 'rdkit_extension_sha256': sha(rdBase.__file__),
            'python': sys.version, 'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
            'thread_settings': {k: os.environ.get(k) for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')}}
    with args.output.open('x') as f:
        f.write(json.dumps(meta, allow_nan=False) + '\n')
        f.flush()
        ordinal = 0
        for ref in refs:
            for seed in (42, 43):
                row = run_case(ref, seed, ordinal)
                f.write(json.dumps({'record': 'row', **row}, allow_nan=False) + '\n')
                f.flush()
                ordinal += 1
                print(f'{ordinal}/{2*len(refs)} {row["name"]} seed={seed} {row["outcome"]}', flush=True)


if __name__ == '__main__':
    main()
