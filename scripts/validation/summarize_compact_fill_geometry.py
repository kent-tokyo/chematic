#!/usr/bin/env python3
"""Validate complete paired compact-fill geometry JSONL and summarize it."""
import collections
import gzip
import hashlib
import importlib.util
import json
import math
import statistics
import sys
from pathlib import Path

from rdkit import Chem, rdBase

if rdBase.rdkitVersion != '2026.09.3':
    raise ValueError('the recorded scorer requires RDKit 2026.09.3')
spec = importlib.util.spec_from_file_location('geometry_probe', 'scripts/validation/compact_fill_geometry_probe.py')
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def percentile(values, fraction):
    values = sorted(values)
    return values[max(0, math.ceil(fraction * len(values)) - 1)] if values else None


sdf, path = Path(sys.argv[1]), Path(sys.argv[2])
with gzip.open(sdf, 'rb') as f:
    refs = list(Chem.ForwardSDMolSupplier(f))
if any(r is None for r in refs):
    raise ValueError('unreadable SDF')
by_name = {r.GetProp('_Name'): r for r in refs}
with (gzip.open(path, 'rt') if path.suffix == '.gz' else open(path)) as f:
    all_rows = [json.loads(line) for line in f]
meta, rows = all_rows[0], all_rows[1:]
if meta['sdf_sha256'] != sha(sdf) or meta['inputs'] != len(refs) or len(by_name) != len(refs):
    raise ValueError('input identity mismatch')
if meta['script_sha256'] != sha(probe.__file__) or meta['verifier_sha256'] != sha(probe.platinum_stereo_strict.__file__):
    raise ValueError('probe or stereo verifier source changed')
if len(rows) != len(refs) * 2 or {(r['name'], r['seed']) for r in rows} != {
    (name, seed) for name in by_name for seed in (42, 43)
}:
    raise ValueError('missing, extra or duplicated molecule/seed rows')
counts = collections.Counter(r['outcome'] for r in rows)
errors = [{'name': r['name'], 'seed': r['seed'], 'stage': r.get('stage'), 'error': r.get('error')}
          for r in rows if r['outcome'] != 'ok']
per_seed = {}
for seed in (42, 43):
    these = [r for r in rows if r['seed'] == seed and r['outcome'] == 'ok']
    data = {'common_success': len(these), 'arms': {}}
    for arm in probe.ARMS:
        tally = collections.Counter()
        times = []
        for row in these:
            ref = by_name[row['name']]
            if row['smiles'] != ref.GetProp('smiles') or set(row['arms']) != set(probe.ARMS):
                raise ValueError(f"reference or arm mismatch: {row['name']}")
            ensemble = row['arms'][arm]
            confs = ensemble['conformers']
            if ensemble['force_field'] != 'MMFF94' or len(confs) > 10 or not math.isfinite(ensemble['seconds']):
                raise ValueError(f"invalid ensemble: {row['name']}/{arm}")
            if not confs:
                tally['empty'] += 1
            else:
                tally['within_1a'] += min(c['crystal_rms'] for c in confs) <= 1.0
            tally['conformers'] += len(confs)
            tally['status_zero'] += sum(c['converged'] for c in confs)
            if arm == 'fill':
                tally['primary_conformers'] += ensemble['primary_count']
                tally['supplemental_conformers'] += len(confs) - ensemble['primary_count']
            # Independently regenerate stored scores and screens from coordinates.
            heavy = Chem.MolFromSmiles(row['smiles'])
            atoms = [a.GetIdx() for a in heavy.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
            bonds = [b.GetIdx() for b in heavy.GetBonds() if b.GetStereo() in (
                Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)]
            if row['declared_atoms'] != atoms or row['declared_bonds'] != bonds:
                raise ValueError(f"declared stereo mismatch: {row['name']}")
            rebuilt = probe.evaluate(ref, heavy, {'conformers': confs})
            for old, new in zip(confs, rebuilt):
                if (abs(old['crystal_rms'] - new['crystal_rms']) > 1e-7 or old['stereo'] != new['stereo']
                    or old['close_heavy_pairs'] != new['close_heavy_pairs']):
                    raise ValueError(f"score or geometry mismatch: {row['name']}/{arm}")
                stereo = old['stereo']
                tally['stereo_violated'] += bool(stereo['violated_atoms'] or stereo['violated_bonds'])
                tally['stereo_unevaluable'] += bool(stereo['unevaluable_atoms'] or stereo['unevaluable_bonds'])
                tally['close_heavy'] += bool(old['close_heavy_pairs'])
                tally['no_declared_stereo'] += not (row['declared_atoms'] or row['declared_bonds'])
            times.append(ensemble['seconds'])
        data['arms'][arm] = {'counts': dict(sorted(tally.items())),
                             'median_seconds': statistics.median(times) if times else None,
                             'p95_seconds_nearest_rank': percentile(times, 0.95)}
    for row in these:
        p, f = row['arms']['primary']['conformers'], row['arms']['fill']['conformers']
        n = row['arms']['fill']['primary_count']
        if len(p) != n or p != f[:n]:
            raise ValueError(f"stored primary prefix changed: {row['name']}")
    ratios = [r['arms']['fill']['seconds'] / r['arms']['primary']['seconds']
              for r in these if r['arms']['primary']['seconds'] > 0]
    deltas = [r['arms']['fill']['seconds'] - r['arms']['primary']['seconds'] for r in these]
    data['paired_fill_vs_primary'] = {
        'median_ratio': statistics.median(ratios) if ratios else None,
        'median_delta_seconds': statistics.median(deltas) if deltas else None,
    }
    per_seed[str(seed)] = data
print(json.dumps({'row_outcomes': dict(sorted(counts.items())), 'errors': errors,
                  'per_seed': per_seed}, indent=2, sort_keys=True))
