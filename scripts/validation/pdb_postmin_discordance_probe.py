#!/usr/bin/env python3
"""Trace exposed PDB cases where the two published-wheel selections disagree."""
import glob
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import sys
from pathlib import Path

import chematic
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolAlign

BASE = Path('benchmarks/2026-12-06-3d-pdb-recent/published-macos-300')
SDF = Path('validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf')
spec = importlib.util.spec_from_file_location('pdb_bench', 'scripts/benchmarks/bench_3d_pdb_recent.py')
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def graph_matches(c, r):
    atoms_c = [(a[1], a[2]) for a in c.atom_table]
    atoms_r = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in r.GetAtoms()]
    bonds_c = sorted((min(a, b), max(a, b), order) for a, b, order, _ in c.bond_table)
    bonds_r = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                      max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())) for b in r.GetBonds())
    return atoms_c == atoms_r and bonds_c == bonds_r and not any(a.GetIsotope() for a in r.GetAtoms())


def rms(ref, heavy_mol, coordinates):
    mol = Chem.Mol(heavy_mol)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    for index, point in enumerate(coordinates[:mol.GetNumAtoms()]):
        conf.SetAtomPosition(index, point)
    mol.AddConformer(conf)
    return rdMolAlign.GetBestRMS(mol, ref, maxMatches=2000)


def measure(row, ref):
    smiles = row['smiles']
    cm = chematic.from_smiles(smiles).add_hydrogens()
    rm = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if not graph_matches(cm, rm):
        raise ValueError('indexed atom charges or bond graph differ, or isotope is present')
    if not AllChem.MMFFHasAllMoleculeParams(rm):
        raise ValueError('MMFF94 parameters unavailable')
    options = AllChem.ETKDGv3()
    options.randomSeed = 42
    options.numThreads = 1
    ids = list(AllChem.EmbedMultipleConfs(rm, 50, options))
    c_start = cm.rdkit_embed_multiple_confs(50, random_seed=42)
    r_start = [rm.GetConformer(i).GetPositions().tolist() for i in ids]
    r_results = AllChem.MMFFOptimizeMoleculeConfs(rm, maxIters=500, numThreads=1)
    r_end = [rm.GetConformer(i).GetPositions().tolist() for i in ids]
    c_results = [cm.rdkit_mmff_optimize(start, max_iters=500) for start in c_start]
    selected = cm.compact_conformer_ensemble(10, candidates=50, random_seed=42, max_iters=500)
    heavy = Chem.RemoveHs(Chem.Mol(rm))
    r_selected = bench.postmin_selection(heavy, [s for s, _ in r_results], [e for _, e in r_results])
    c_selected = [entry['candidate_index'] for entry in selected['conformers']]
    candidates = []
    for i in range(max(len(r_start), len(c_start))):
        candidate = {'index': i}
        if i < len(r_start):
            candidate['rdkit'] = {'start': r_start[i], 'end': r_end[i], 'status': r_results[i][0],
                                  'energy': r_results[i][1], 'crystal_rms': rms(ref, heavy, r_end[i])}
        if i < len(c_start):
            status, energy, coords = c_results[i]
            candidate['chematic'] = {'start': c_start[i], 'end': coords, 'status': status,
                                     'energy': energy, 'crystal_rms': rms(ref, heavy, coords)}
        if i < min(len(r_start), len(c_start)):
            candidate['start_max_component_difference'] = float(np.max(np.abs(np.asarray(r_start[i]) - np.asarray(c_start[i]))))
        candidates.append(candidate)
    return {'rdkit_selected_indices': r_selected, 'chematic_selected_indices': c_selected,
            'compact_conformers': selected['conformers'], 'candidates': candidates}


def main():
    if rdBase.rdkitVersion != '2026.09.3' or chematic.__version__ != '1.3.0':
        raise ValueError('requires published RDKit 2026.09.3 and chematic 1.3.0')
    refs = {m.GetProp('_Name'): m for m in Chem.SDMolSupplier(str(SDF)) if m is not None}
    rows = []
    for filename in sorted(glob.glob(str(BASE / 'seed42-shard*.json.gz'))):
        with gzip.open(filename, 'rt') as stream:
            rows.extend(json.load(stream)['rows'])
    discordant = []
    for row in rows:
        a, b = (row['arms'][arm] for arm in ('rdkit-v3-postmin10', 'chematic-compact10'))
        if a['outcome'] == b['outcome'] == 'ok' and (min(a['rms_optimized']) <= 1) != (min(b['rms_optimized']) <= 1):
            discordant.append(row)
    metadata = {'script_sha256': sha(__file__), 'sdf_sha256': sha(SDF), 'python': sys.version,
                'platform': platform.platform(), 'rdkit': rdBase.rdkitVersion,
                'chematic': chematic.__version__, 'numpy': np.__version__, 'input_count': len(rows),
                'discordant_count': len(discordant), 'seed': 42, 'candidates': 50, 'max_iters': 500,
                'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS')}
    with Path(sys.argv[1]).open('x') as stream:
        stream.write(json.dumps({'record': 'metadata', **metadata}) + '\n')
        stream.flush()
        for index, row in enumerate(discordant):
            result = {'record': 'row', 'name': row['name'], 'smiles': row['smiles'],
                      'original_best_rdkit': min(row['arms']['rdkit-v3-postmin10']['rms_optimized']),
                      'original_best_chematic': min(row['arms']['chematic-compact10']['rms_optimized'])}
            try:
                result.update(measure(row, refs[row['name']]))
                result['outcome'] = 'ok'
            except Exception as exc:
                result['outcome'] = 'error'
                result['error'] = f'{type(exc).__name__}: {exc}'
            stream.write(json.dumps(result) + '\n')
            stream.flush()
            print(f'{index + 1}/{len(discordant)} {row["name"]} {result["outcome"]}', flush=True)


if __name__ == '__main__':
    main()
