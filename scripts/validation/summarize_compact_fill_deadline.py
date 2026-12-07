#!/usr/bin/env python3
"""Audit warmed deadline results against the recorded unlimited run."""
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
    raise ValueError('requires RDKit 2026.09.3')
spec = importlib.util.spec_from_file_location('geometry_probe', 'scripts/validation/compact_fill_geometry_probe.py')
geometry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geometry)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def records(path):
    path = Path(path)
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else open(path)) as stream:
        return [json.loads(line) for line in stream]


def percentile(values):
    return sorted(values)[math.ceil(0.95 * len(values)) - 1] if values else None


sdf, limited, unlimited = map(Path, sys.argv[1:4])
with gzip.open(sdf, 'rb') as stream:
    refs = list(Chem.ForwardSDMolSupplier(stream))
if any(ref is None for ref in refs):
    raise ValueError('unreadable input SDF')
by_name = {m.GetProp('_Name'): m for m in refs}
one, previous = records(limited), records(unlimited)
meta, rows = one[0], one[1:]
if (meta['sdf_sha256'] != sha(sdf) or meta['inputs'] != len(refs) or len(by_name) != len(refs)
    or meta['script_sha256'] != sha('scripts/validation/compact_fill_deadline_probe.py')
    or meta['geometry_probe_sha256'] != sha(geometry.__file__)
    or meta['stereo_verifier_sha256'] != sha(geometry.platinum_stereo_strict.__file__)
    or meta['rdkit_extension_sha256'] != sha(rdBase.__file__)):
    raise ValueError('input or scorer provenance mismatch')
old_meta, old_rows = previous[0], previous[1:]
if (old_meta['sdf_sha256'] != sha(sdf) or old_meta['extension_sha256'] != meta['extension_sha256']
    or old_meta['rdkit_extension_sha256'] != meta['rdkit_extension_sha256']
    or old_meta['script_sha256'] != meta['geometry_probe_sha256']
    or old_meta['verifier_sha256'] != meta['stereo_verifier_sha256']):
    raise ValueError('unlimited run uses a different input or binary')
expected = {(name, seed) for name in by_name for seed in (42, 43)}
if len(rows) != len(expected) or {(r['name'], r['seed']) for r in rows} != expected:
    raise ValueError('missing or duplicated limited rows')
old = {(r['name'], r['seed']): r for r in old_rows}
if len(old_rows) != len(expected) or set(old) != expected:
    raise ValueError('missing or duplicated unlimited rows')
out = {'inputs': len(refs), 'deadline_s': meta['deadline_s'], 'per_seed': {}}
for seed in (42, 43):
    selected = [r for r in rows if r['seed'] == seed]
    summary = {'inputs': len(selected), 'arms': {}}
    for arm in geometry.ARMS:
        counts = collections.Counter()
        times = []
        for row in selected:
            ref = by_name[row['name']]
            if row['smiles'] != ref.GetProp('smiles') or set(row['arms']) != set(geometry.ARMS):
                raise ValueError(f"reference or arms differ: {row['name']}")
            arm_result = row['arms'][arm]
            outcome = arm_result['outcome']
            counts[outcome] += 1
            if outcome != 'ok':
                if 'scored' in arm_result or 'conformers' in arm_result:
                    raise ValueError(f"non-success included partial output: {row['name']}/{arm}")
                continue
            if not 0 <= arm_result['wall_s'] <= meta['deadline_s'] or arm_result['force_field'] != 'MMFF94':
                raise ValueError(f"invalid timing or force field: {row['name']}/{arm}")
            if old[(row['name'], seed)]['outcome'] != 'ok':
                raise ValueError(f"unlimited result missing: {row['name']}")
            scored = arm_result['scored']
            ref_result = old[(row['name'], seed)]['arms'][arm]['conformers']
            if scored != ref_result:
                raise ValueError(f"deadline output differs from unlimited: {row['name']}/{arm}")
            heavy = Chem.MolFromSmiles(row['smiles'])
            rechecked = geometry.evaluate(ref, heavy, {'conformers': scored})
            for left, right in zip(scored, rechecked):
                if (abs(left['crystal_rms'] - right['crystal_rms']) > 1e-7 or left['stereo'] != right['stereo']
                    or left['close_heavy_pairs'] != right['close_heavy_pairs']):
                    raise ValueError(f"score or screen mismatch: {row['name']}/{arm}")
                s = left['stereo']
                counts['stereo_violated'] += bool(s['violated_atoms'] or s['violated_bonds'])
                counts['stereo_unevaluable'] += bool(s['unevaluable_atoms'] or s['unevaluable_bonds'])
                counts['close_heavy'] += bool(left['close_heavy_pairs'])
            counts['conformers'] += len(scored)
            counts['within_1a_over_all_inputs'] += bool(scored and min(c['crystal_rms'] for c in scored) <= 1)
            times.append(arm_result['wall_s'])
        if counts['ok'] + counts['timeout'] != len(selected):
            all_p95 = {'unavailable': 'non-timeout failure or empty output'}
        elif len(times) < math.ceil(0.95 * len(selected)):
            all_p95 = {'right_censored_at_seconds': meta['deadline_s']}
        else:
            all_p95 = {'seconds': sorted(times)[math.ceil(0.95 * len(selected)) - 1]}
        summary['arms'][arm] = {'counts': dict(sorted(counts.items())),
                                'successful_median_seconds': statistics.median(times) if times else None,
                                'successful_p95_seconds': percentile(times),
                                'all_input_p95': all_p95}
    out['per_seed'][str(seed)] = summary
print(json.dumps(out, indent=2, sort_keys=True))
