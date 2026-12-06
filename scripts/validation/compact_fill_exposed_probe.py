#!/usr/bin/env python3
"""Compare two-stage selection on exposed PDB inputs using a public wheel.

This simulates the fill policy using the published selection API; it is not a
timing comparison or a validation of the source-built fill implementation.
"""
import glob
import gzip
import hashlib
import json
import os
import platform
import sys
from pathlib import Path

import chematic
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolAlign

SDF = Path('validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rms(ref, mol, coords):
    copy = Chem.Mol(mol)
    conf = Chem.Conformer(copy.GetNumAtoms())
    for i, point in enumerate(coords[:copy.GetNumAtoms()]):
        conf.SetAtomPosition(i, point)
    copy.AddConformer(conf)
    return rdMolAlign.GetBestRMS(copy, ref, maxMatches=2000)


def run(row, ref):
    original = row['arms']['chematic-compact10']
    result = {'name': row['name'], 'smiles': row['smiles'], 'original_outcome': original['outcome'],
              'original_force_field': original.get('ff')}
    if original['outcome'] != 'ok' or original.get('ff') != 'MMFF94':
        result['outcome'] = 'outside_mmff_scope'
        return result
    cm = chematic.from_smiles(row['smiles']).add_hydrogens()
    heavy = Chem.MolFromSmiles(row['smiles'])
    rm = Chem.AddHs(heavy)
    ca = [(a[1], a[2]) for a in cm.atom_table]
    ra = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in rm.GetAtoms()]
    cb = sorted((min(a, b), max(a, b), o) for a, b, o, _ in cm.bond_table)
    rb = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                 str(b.GetBondType())) for b in rm.GetBonds())
    if ca != ra or cb != rb or any(a.GetIsotope() for a in rm.GetAtoms()) or not AllChem.MMFFHasAllMoleculeParams(rm):
        raise ValueError('atom/bond graph, isotope, or MMFF parameter check failed')
    full = cm.compact_conformer_ensemble(50, candidates=50, rms_threshold=0.0, random_seed=42, max_iters=500)
    if full['force_field'] != 'MMFF94':
        raise ValueError('published compact did not use MMFF94')
    candidates = full['conformers']
    coords = [c['coordinates'] for c in candidates]
    primary = cm.select_energy_ranked_diverse(coords, list(range(len(coords))), max_conformers=10,
                                               rmsd_threshold=1.0, use_symmetry=True)
    order = primary + [i for i in range(len(coords)) if i not in primary]
    fill = cm.select_energy_ranked_diverse([coords[i] for i in order], list(range(len(order))),
                                            max_conformers=10, rmsd_threshold=0.5, use_symmetry=True)
    selected = [order[i] for i in fill]
    if selected[:len(primary)] != primary:
        raise ValueError('primary prefix not retained')
    scores = {str(i): rms(ref, heavy, coords[i]) for i in selected}
    original_best = min(original['rms_optimized'])
    baseline_best = min(scores[str(i)] for i in primary)
    if len(primary) != original['n'] or abs(baseline_best - original_best) > 1e-6:
        raise ValueError(f'baseline not reproduced: n={len(primary)}/{original["n"]}, rms={baseline_best}/{original_best}')
    result.update({'outcome': 'ok', 'candidate_count': len(candidates), 'primary_indices': primary,
                   'fill_indices': selected, 'candidate_indices': [c['candidate_index'] for c in candidates],
                   'scores': scores, 'primary_best': baseline_best,
                   'fill_best': min(scores.values()), 'original_best': original_best})
    return result


def main():
    if chematic.__version__ != '1.3.0' or rdBase.rdkitVersion != '2026.09.3':
        raise ValueError('requires public chematic 1.3.0 and RDKit 2026.09.3')
    input_dir, output = Path(sys.argv[1]), Path(sys.argv[2])
    files = sorted(glob.glob(str(input_dir / 'seed42-shard*.json*')))
    if len(files) != 10:
        raise ValueError('expected ten original shards')
    rows = []
    for name in files:
        with (gzip.open(name, 'rt') if name.endswith('.gz') else open(name)) as stream:
            data = json.load(stream)
        if (data['seed'], data['confs'], data['mmff_iters']) != (42, 50, 500):
            raise ValueError('unexpected original parameters')
        rows.extend(data['rows'])
    refs = {m.GetProp('_Name'): m for m in Chem.SDMolSupplier(str(SDF)) if m is not None}
    if len(rows) != 300 or len(refs) != 300 or {r['name'] for r in rows} != set(refs):
        raise ValueError('original corpus is incomplete or contains duplicate names')
    metadata = {'record': 'metadata', 'input_count': len(rows), 'script_sha256': sha(__file__),
                'sdf_sha256': sha(SDF), 'python': sys.version, 'platform': platform.platform(),
                'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
                'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS'),
                'original_shards': {Path(f).name: sha(f) for f in files}}
    with output.open('x') as stream:
        stream.write(json.dumps(metadata) + '\n')
        stream.flush()
        for index, row in enumerate(rows):
            try:
                result = run(row, refs[row['name']])
            except Exception as exc:
                result = {'name': row['name'], 'outcome': 'error', 'error': f'{type(exc).__name__}: {exc}'}
            stream.write(json.dumps({'record': 'row', **result}) + '\n')
            stream.flush()
            if (index + 1) % 25 == 0:
                print(f'{index + 1}/{len(rows)}', flush=True)


if __name__ == '__main__':
    main()
