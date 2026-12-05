#!/usr/bin/env python3
"""Investigate duplicate conformers and a greedy larger-pool prototype."""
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
from platinum_development_probe import graph_matches, rms_values, stereo_violations
from quality_retry_platinum_development import (
    MANIFEST, MIRROR_SHA256, SPLIT, digest, reference_without_explicit_hydrogens,
)


def as_reference(mol, coords):
    ref = Chem.Mol(mol)
    ref.RemoveAllConformers()
    conf = Chem.Conformer(ref.GetNumAtoms())
    for i, pos in enumerate(coords):
        conf.SetAtomPosition(i, pos)
    ref.AddConformer(conf)
    return Chem.RemoveHs(ref)


def pairwise(mol, conformers):
    pairs = []
    for i in range(len(conformers)):
        ref = as_reference(mol, conformers[i])
        for j in range(i + 1, len(conformers)):
            pairs.append({'i': i, 'j': j, 'rmsd': rms_values(mol, ref, [conformers[j]])[0]})
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sdf-gz', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--limit', default=20, type=int)
    args = parser.parse_args()
    if args.limit < 1 or digest(args.sdf_gz) != MIRROR_SHA256:
        parser.error('positive limit and matching mirror archive required')
    RDLogger.DisableLog('rdApp.*')
    split, manifest = json.loads(SPLIT.read_text()), json.loads(MANIFEST.read_text())
    if split['source_sha256'] != manifest['source_sha256']:
        parser.error('split and manifest sources differ')
    selected = sorted((r for r in split['rows'] if r.get('split') == 'development'),
                      key=lambda r: hashlib.sha256(r['name'].encode()).digest())[:args.limit]
    selected = {r['index']: r for r in selected}
    result = {'scope': 'mirrored Platinum development subset; greedy diversity prototype',
              'mirror_archive_sha256': digest(args.sdf_gz), 'split_sha256': digest(SPLIT),
              'manifest_sha256': digest(MANIFEST), 'script_sha256': digest(__file__),
              'reference_helper_sha256': digest(Path(__file__).with_name('quality_retry_platinum_development.py')),
              'extension_sha256': digest(extension.__file__), 'rdkit': rdBase.rdkitVersion,
              'python': sys.version.split()[0], 'platform': platform.platform(),
              'rayon_num_threads': os.getenv('RAYON_NUM_THREADS'), 'seed': 42, 'output_count': 4,
              'additional_pool': 8, 'min_symmetry_rmsd': 0.5, 'initial_iters': 200,
              'retry_iters': 400, 'selection': 'development sorted by SHA256(name)', 'rows': []}
    with gzip.open(args.sdf_gz, 'rb') as source:
        for index, ref in enumerate(Chem.ForwardSDMolSupplier(source, removeHs=False)):
            if index not in selected:
                continue
            row = {'index': index, 'name': selected[index]['name']}
            try:
                if ref is None or ref.GetProp('_Name') != row['name']:
                    raise ValueError('mirror name or index mismatch')
                heavy = reference_without_explicit_hydrogens(ref)
                smiles = Chem.MolToSmiles(heavy, isomericSmiles=True)
                graph = Chem.MolFromSmiles(smiles)
                expected = Chem.MolFromSmiles(manifest['molecules'][index]['smiles'])
                if graph is None or expected is None or Chem.MolToSmiles(expected, isomericSmiles=True) != smiles or len(Chem.GetMolFrags(graph)) != 1:
                    raise ValueError('graph mismatch or multifragment')
                mol = Chem.AddHs(graph)
                if not AllChem.MMFFHasAllMoleculeParams(mol):
                    raise ValueError('RDKit MMFF parameters unavailable')
                other = chematic.from_smiles(smiles).add_hydrogens()
                if not graph_matches(other, mol):
                    raise ValueError('indexed graph mismatch')
                initial = other.etkdg_embed_multiple_confs_mmff_best_gradient(4, random_seed=42, max_mmff_iters=200)
                start = time.perf_counter()
                baseline = other.etkdg_embed_multiple_confs_mmff_best_gradient(
                    4, random_seed=42, max_mmff_iters=200, retry_max_iters=400, retry_candidates=4)
                baseline_seconds = time.perf_counter() - start
                start = time.perf_counter()
                pool = other.etkdg_embed_multiple_confs_mmff_best_gradient(
                    8, random_seed=42, max_mmff_iters=200, retry_max_iters=400, retry_candidates=8)
                # Prefer converged entries, then low energy; this need not
                # preserve the lowest unfinished-energy candidate.
                candidates = sorted(baseline + pool, key=lambda c: (c[0] != 0, c[1]))
                selected_candidates, references = [], []
                for candidate in candidates:
                    if all(rms_values(mol, existing, [candidate[2]])[0] >= 0.5 for existing in references):
                        selected_candidates.append(candidate)
                        references.append(as_reference(mol, candidate[2]))
                    if len(selected_candidates) == 4:
                        break
                prototype_seconds = baseline_seconds + time.perf_counter() - start
                rdkit_mol = Chem.Mol(mol)
                options = AllChem.ETKDGv3()
                options.randomSeed, options.numThreads = 42, 1
                ids = list(AllChem.EmbedMultipleConfs(rdkit_mol, numConfs=4, params=options))
                if ids:
                    AllChem.MMFFOptimizeMoleculeConfs(rdkit_mol, numThreads=1, maxIters=200)
                rdkit_coords = [[list(rdkit_mol.GetConformer(cid).GetAtomPosition(i)) for i in range(mol.GetNumAtoms())] for cid in ids]
                def output(candidates):
                    coords = [c[2] for c in candidates]
                    return {'count': len(coords), 'statuses': [c[0] for c in candidates],
                            'energies': [c[1] for c in candidates],
                            'rmsd_to_reference': rms_values(mol, heavy, coords),
                            'stereo': stereo_violations(mol, coords), 'pairs': pairwise(mol, coords)}
                row.update(status='ok', smiles=smiles, before_retry=output(initial), baseline=output(baseline),
                           prototype=output(selected_candidates), baseline_seconds=baseline_seconds,
                           prototype_seconds=prototype_seconds,
                           rdkit={'count': len(rdkit_coords), 'pairs': pairwise(mol, rdkit_coords)})
            except Exception as exc:
                row.update(status='error', error=f'{type(exc).__name__}: {exc}')
            result['rows'].append(row)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
            print(index, row['name'], row['status'], flush=True)
    if len(result['rows']) != len(selected):
        raise RuntimeError('mirror missing selected records')


if __name__ == '__main__':
    main()
