#!/usr/bin/env python3
"""Audit stored candidate coordinates against the PDB discordance results."""
import collections
import glob
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolAlign

if rdBase.rdkitVersion != '2026.09.3':
    raise ValueError('requires RDKit 2026.09.3 for the recorded scorer')
path = Path(sys.argv[1])
opener = gzip.open if path.suffix == '.gz' else open
with opener(path, 'rt') as stream:
    records = [json.loads(line) for line in stream]
meta, rows = records[0], records[1:]
if len(rows) != meta['discordant_count'] or len({r['name'] for r in rows}) != len(rows):
    raise ValueError('discordant rows missing or duplicated')
original = []
for filename in sorted(glob.glob('benchmarks/2026-12-06-3d-pdb-recent/published-macos-300/seed42-shard*.json.gz')):
    with gzip.open(filename, 'rt') as stream:
        original.extend(json.load(stream)['rows'])
expected = {}
for row in original:
    a, b = (row['arms'][arm] for arm in ('rdkit-v3-postmin10', 'chematic-compact10'))
    if a['outcome'] == b['outcome'] == 'ok' and (min(a['rms_optimized']) <= 1) != (min(b['rms_optimized']) <= 1):
        expected[row['name']] = (row['smiles'], min(a['rms_optimized']), min(b['rms_optimized']))
if len(original) != meta['input_count'] or set(expected) != {r['name'] for r in rows}:
    raise ValueError('original input or discordant membership mismatch')
refs = {m.GetProp('_Name'): m for m in Chem.SDMolSupplier(
    'validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf') if m is not None}
counts = collections.Counter()
results = []
for row in rows:
    if (row['smiles'], row['original_best_rdkit'], row['original_best_chematic']) != expected[row['name']]:
        raise ValueError(f"original score or SMILES mismatch: {row['name']}")
    if row['outcome'] != 'ok':
        counts['error'] += 1
        results.append({'name': row['name'], 'outcome': row['outcome'], 'error': row['error']})
        continue
    candidates = row['candidates']
    if len(candidates) != 50 or [x['index'] for x in candidates] != list(range(50)):
        raise ValueError(f"candidate count or order differs: {row['name']}")
    compact = row['compact_conformers']
    if [c['candidate_index'] for c in compact] != row['chematic_selected_indices']:
        raise ValueError(f"compact index mismatch: {row['name']}")
    mol = Chem.MolFromSmiles(row['smiles'])
    def crystal_rms(coords):
        m = Chem.Mol(mol)
        c = Chem.Conformer(m.GetNumAtoms())
        for index, point in enumerate(coords[:m.GetNumAtoms()]):
            c.SetAtomPosition(index, point)
        m.AddConformer(c)
        return rdMolAlign.GetBestRMS(m, refs[row['name']], maxMatches=2000)

    for candidate in candidates:
        for arm in ('rdkit', 'chematic'):
            score = crystal_rms(candidate[arm]['end'])
            if abs(score - candidate[arm]['crystal_rms']) > 1e-7:
                raise ValueError(f"candidate score not reproduced: {row['name']}")
        delta = float(np.max(np.abs(np.asarray(candidate['rdkit']['start']) -
                                    np.asarray(candidate['chematic']['start']))))
        if abs(delta - candidate['start_max_component_difference']) > 1e-10:
            raise ValueError(f"start-coordinate difference not reproduced: {row['name']}")
    actual_rms = []
    max_independent_delta = 0.0
    for conf in compact:
        idx = conf['candidate_index']
        independent = candidates[idx]['chematic']['end']
        max_independent_delta = max(max_independent_delta, float(np.max(
            np.abs(np.asarray(conf['coordinates']) - np.asarray(independent)))))
        actual_rms.append(crystal_rms(conf['coordinates']))
    rd_all = min(c['rdkit']['crystal_rms'] for c in candidates)
    ch_all = min(c['chematic']['crystal_rms'] for c in candidates)
    rd_selected = min(candidates[i]['rdkit']['crystal_rms'] for i in row['rdkit_selected_indices'])
    ch_selected = min(actual_rms)
    if abs(rd_selected - row['original_best_rdkit']) > 1e-7 or abs(ch_selected - row['original_best_chematic']) > 1e-7:
        raise ValueError(f"selected score not reproduced: {row['name']}")
    start_diffs = [c['start_max_component_difference'] for c in candidates]
    counts['ok'] += 1
    counts['both_all_candidates_hit'] += rd_all <= 1 and ch_all <= 1
    counts['rdkit_all_hit_but_selected_miss'] += rd_all <= 1 and rd_selected > 1
    counts['chematic_all_hit_but_selected_miss'] += ch_all <= 1 and ch_selected > 1
    counts['all_same_index_starts_within_1e-6'] += max(start_diffs) <= 1e-6
    counts['all_compact_positions_match_separate_minimization'] += max_independent_delta <= 1e-6
    results.append({'name': row['name'], 'rdkit_all_best': rd_all, 'chematic_all_best': ch_all,
                    'rdkit_selected_best': rd_selected, 'chematic_selected_best': ch_selected,
                    'start_max_difference': max(start_diffs),
                    'compact_vs_independent_max_difference': max_independent_delta})
print(json.dumps({'input': len(rows), 'counts': dict(sorted(counts.items())), 'rows': results}, indent=2))
