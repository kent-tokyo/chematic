#!/usr/bin/env python3
"""Check source-wheel filled outputs against the published-wheel simulation."""
import collections
import glob
import gzip
import json
import sys
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import rdMolAlign

if rdBase.rdkitVersion != '2026.09.3':
    raise ValueError('requires RDKit 2026.09.3')


def records(path):
    path = Path(path)
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else open(path)) as stream:
        return [json.loads(line) for line in stream]


sim = records(sys.argv[1])
source = records(sys.argv[2])
by_name = {r['name']: r for r in sim[1:]}
rows = source[1:]
if len(sim)-1 != 300 or len(by_name) != 300 or len(rows) != source[0]['selected_count'] or len({r['name'] for r in rows}) != len(rows):
    raise ValueError('missing or duplicated source or simulation rows')
original = []
for path in sorted(glob.glob(str(Path(sys.argv[3]) / 'seed42-shard*.json*'))):
    with (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)) as stream:
        original.extend(json.load(stream)['rows'])
expected_names = set()
for row in original:
    a, b = (row['arms'][arm] for arm in ('rdkit-v3-postmin10', 'chematic-compact10'))
    if a['outcome'] == b['outcome'] == 'ok' and (min(a['rms_optimized']) <= 1) != (min(b['rms_optimized']) <= 1):
        expected_names.add(row['name'])
if len(original) != 300 or {r['name'] for r in rows} != expected_names:
    raise ValueError('source cases do not match the original disagreements')
refs = {m.GetProp('_Name'): m for m in Chem.SDMolSupplier(
    'validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf') if m is not None}
counts = collections.Counter(r['outcome'] for r in rows)
issues = []
for row in rows:
    if row['outcome'] != 'ok':
        issues.append({'name': row['name'], 'error': row.get('error')})
        continue
    original = by_name[row['name']]
    if original['outcome'] != 'ok' or original['smiles'] != row['smiles']:
        raise ValueError(f"simulation mismatch: {row['name']}")
    ensemble = row['ensemble']
    filled = ensemble['conformers']
    n = ensemble['primary_count']
    expected = [original['candidate_indices'][i] for i in original['fill_indices']]
    if [c['candidate_index'] for c in filled] != expected or n != len(original['primary_indices']):
        raise ValueError(f"selection indices differ: {row['name']}")
    heavy = Chem.MolFromSmiles(row['smiles'])
    scores = []
    for conf in filled:
        mol = Chem.Mol(heavy)
        coords = Chem.Conformer(mol.GetNumAtoms())
        for i, point in enumerate(conf['coordinates'][:mol.GetNumAtoms()]):
            coords.SetAtomPosition(i, point)
        mol.AddConformer(coords)
        scores.append(rdMolAlign.GetBestRMS(mol, refs[row['name']], maxMatches=2000))
    expected_scores = [original['scores'][str(i)] for i in original['fill_indices']]
    if any(abs(a-b) > 1e-6 for a, b in zip(scores, row['scores'])) or any(
        abs(a-b) > 1e-6 for a, b in zip(scores, expected_scores)
    ):
        raise ValueError(f"source or simulated score differs: {row['name']}")
    counts['same_indices_and_scores'] += 1
    counts['primary_within_1a'] += min(scores[:n]) <= 1
    counts['fill_within_1a'] += min(scores) <= 1
    counts['additional_conformers'] += len(scores) - n
print(json.dumps({'counts': dict(sorted(counts.items())), 'issues': issues}, indent=2, sort_keys=True))
