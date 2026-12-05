#!/usr/bin/env python3
"""Measure optional MMFF gradient checks against unchecked quality search."""
import argparse
import gzip
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import chematic
import chematic.chematic as extension
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
from platinum_development_probe import graph_matches
from quality_retry_development import independent_score
from quality_diversity_development import pairwise
from quality_retry_platinum_development import (
    MANIFEST, MIRROR_SHA256, SPLIT, digest, metrics, reference_without_explicit_hydrogens,
)


def rdkit_with_budget(mol, seconds, max_attempts):
    coords, statuses = [], []
    attempted = failures = late = 0
    start = time.perf_counter()
    while attempted < max_attempts and time.perf_counter() - start < seconds:
        attempted += 1
        probe = Chem.Mol(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42 * attempted
        params.numThreads = 1
        status = AllChem.EmbedMolecule(probe, params)
        if status == 0:
            status = AllChem.MMFFOptimizeMolecule(probe, maxIters=200)
            conformer = probe.GetConformer()
            position = [list(conformer.GetAtomPosition(i)) for i in range(probe.GetNumAtoms())]
        else:
            failures += 1
            position = None
        if time.perf_counter() - start <= seconds:
            if position is not None:
                coords.append(position)
                statuses.append(status)
        else:
            late += 1
            break
    return coords, statuses, {'budget_seconds': seconds, 'wall_seconds': time.perf_counter() - start,
                              'attempted': attempted, 'embedding_failures': failures,
                              'late_attempts_excluded': late, 'cap': max_attempts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sdf-gz', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--limit', type=int, default=80)
    parser.add_argument('--offset', type=int, default=20)
    parser.add_argument('--repeat', type=int, default=3)
    parser.add_argument('--max-attempts', type=int, default=128)
    args = parser.parse_args()
    if min(args.limit, args.repeat, args.max_attempts) < 1 or args.offset < 0 or digest(args.sdf_gz) != MIRROR_SHA256:
        parser.error('positive limit, repeat and max-attempts and matching mirror required')
    RDLogger.DisableLog('rdApp.*')
    split, manifest = json.loads(SPLIT.read_text()), json.loads(MANIFEST.read_text())
    if split['source_sha256'] != manifest['source_sha256']:
        parser.error('split and exposure source differ')
    selected = sorted((r for r in split['rows'] if r.get('split') == 'development'),
                      key=lambda r: hashlib.sha256(r['name'].encode()).digest())[args.offset:args.offset + args.limit]
    selected = {r['index']: r for r in selected}
    result = {'scope': 'pinned mirrored Platinum development; unchecked and gradient-checked quality search',
              'mirror_archive_sha256': digest(args.sdf_gz), 'split_sha256': digest(SPLIT),
              'manifest_sha256': digest(MANIFEST), 'script_sha256': digest(__file__),
              'reference_helper_sha256': digest(Path(__file__).with_name('quality_retry_platinum_development.py')),
              'extension_sha256': digest(extension.__file__), 'rdkit': rdBase.rdkitVersion,
              'python': sys.version.split()[0], 'platform': platform.platform(),
              'rayon_num_threads': os.getenv('RAYON_NUM_THREADS'), 'seed': 42,
              'quality_returned_limit': 4, 'initial_iters': 200, 'retry_iters': 400,
              'retry_candidates': 4, 'diversity_rmsd': 0.1, 'gradient_tolerance': 0.01, 'repeat': args.repeat, 'max_attempts': args.max_attempts,
              'selection': 'development partition sorted by SHA256(name)', 'offset': args.offset, 'limit': args.limit, 'rows': []}
    with gzip.open(args.sdf_gz, 'rb') as stream:
        for index, ref in enumerate(Chem.ForwardSDMolSupplier(stream, removeHs=False)):
            if index not in selected:
                continue
            entry = selected[index]
            row = {'index': index, 'name': entry['name']}
            try:
                if ref is None or ref.GetProp('_Name') != entry['name']:
                    raise ValueError('mirror name or index mismatch')
                heavy = reference_without_explicit_hydrogens(ref)
                smiles = Chem.MolToSmiles(heavy, isomericSmiles=True)
                graph = Chem.MolFromSmiles(smiles)
                expected = Chem.MolFromSmiles(manifest['molecules'][index]['smiles'])
                if graph is None or expected is None or Chem.MolToSmiles(expected, isomericSmiles=True) != smiles or len(Chem.GetMolFrags(graph)) != 1:
                    raise ValueError('mirror graph mismatch, invalid or multifragment')
                mol = Chem.AddHs(graph)
                if not AllChem.MMFFHasAllMoleculeParams(mol):
                    raise ValueError('RDKit MMFF parameters unavailable')
                other = chematic.from_smiles(smiles).add_hydrogens()
                if not graph_matches(other, mol):
                    raise ValueError('indexed graph mismatch')
                row.update(status='ok', smiles=smiles, pairs=[])
                for _ in range(args.repeat):
                    start = time.perf_counter()
                    baseline = other.etkdg_embed_multiple_confs_mmff_best_gradient(
                        4, random_seed=42, max_mmff_iters=200,
                        retry_max_iters=400, retry_candidates=4, diversity_rmsd=0.1)
                    baseline_seconds = time.perf_counter() - start
                    start = time.perf_counter()
                    quality = other.etkdg_embed_multiple_confs_mmff_best_gradient(
                        4, random_seed=42, max_mmff_iters=200,
                        retry_max_iters=400, retry_candidates=4, diversity_rmsd=0.1, gradient_tolerance=0.01)
                    budget = time.perf_counter() - start
                    rdcoords, rdstatus, timing = rdkit_with_budget(mol, budget, args.max_attempts)
                    base_coords = [c[2] for c in baseline]
                    diverse_coords = [c[2] for c in quality]
                    base = metrics(mol, heavy, base_coords, [c[0] for c in baseline], [c[1] for c in baseline])
                    q = metrics(mol, heavy, diverse_coords, [c[0] for c in quality], [c[1] for c in quality])
                    r = metrics(mol, heavy, rdcoords, rdstatus, [])
                    base['independent_mmff'] = [independent_score(mol, c) for c in base_coords]
                    q['independent_mmff'] = [independent_score(mol, c) for c in diverse_coords]
                    r['independent_mmff'] = [independent_score(mol, c) for c in rdcoords]
                    base['pairwise'] = pairwise(mol, base_coords)
                    q['pairwise'] = pairwise(mol, diverse_coords)
                    row['pairs'].append({'baseline': base, 'checked': q, 'rdkit': r,
                                         'same_coordinates': base_coords == diverse_coords,
                                         'baseline_seconds': baseline_seconds, 'rdkit_timing': timing})
            except Exception as exc:
                row['status'], row['error'] = 'error', f'{type(exc).__name__}: {exc}'
            result['rows'].append(row)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
            print(index, row['name'], row['status'], flush=True)
    if len(result['rows']) != len(selected):
        raise RuntimeError('mirror missing selected records')


if __name__ == '__main__':
    main()
