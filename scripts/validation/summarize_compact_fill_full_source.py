#!/usr/bin/env python3
"""Recompute source-fill scores, screens and public-simulation agreement."""
import collections
import gzip
import importlib.util
import json
import sys
from pathlib import Path

from rdkit import Chem, rdBase

spec = importlib.util.spec_from_file_location('full_probe', 'scripts/validation/compact_fill_full_source_probe.py')
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def records(path):
    path = Path(path)
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else open(path)) as stream:
        return [json.loads(line) for line in stream]


data = records(sys.argv[1])
meta, rows = data[0], data[1:]
if (meta['sdf_sha256'] != probe.sha(probe.SDF) or meta['simulation_sha256'] != probe.sha(probe.SIM)
    or meta['script_sha256'] != probe.sha(probe.__file__)
    or meta['geometry_probe_sha256'] != probe.sha(probe.geometry.__file__)
    or meta['stereo_verifier_sha256'] != probe.sha(probe.geometry.platinum_stereo_strict.__file__)
    or meta['extension_sha256'] != probe.EXPECTED_CHEMATIC or meta['rdkit_extension_sha256'] != probe.sha(rdBase.__file__)
    or probe.sha(next(Path(probe.chematic.__file__).parent.glob('*.so'))) != probe.EXPECTED_CHEMATIC):
    raise ValueError('source, inputs, verifier or binary provenance mismatch')
refs = list(Chem.SDMolSupplier(str(probe.SDF)))
if any(ref is None for ref in refs):
    raise ValueError('unreadable reference')
by_name = {ref.GetProp('_Name'): ref for ref in refs}
simulation = records(probe.SIM)
sim_by_name = {r['name']: r for r in simulation[1:]}
if (len(rows) != 300 or len(by_name) != 300 or len(sim_by_name) != 300
    or {r['name'] for r in rows} != set(by_name) or set(sim_by_name) != set(by_name)):
    raise ValueError('input, simulation or source rows missing or duplicated')
counts = collections.Counter(r['outcome'] for r in rows)
issues, gains, mismatches, pair_findings = [], [], [], []
for row in rows:
    name, ref = row['name'], by_name[row['name']]
    expected = sim_by_name[name]
    if row['smiles'] != ref.GetProp('smiles') or row['simulation_outcome'] != expected['outcome']:
        raise ValueError(f'input or simulation outcome differs: {name}')
    heavy = Chem.MolFromSmiles(row['smiles'])
    rdkit = Chem.AddHs(heavy)
    candidate = probe.chematic.from_smiles(row['smiles']).add_hydrogens()
    prefix = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in heavy.GetAtoms()]
    actual = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in rdkit.GetAtoms()][:len(prefix)]
    if prefix != actual or not probe.geometry.verify_indexed_graph(candidate, rdkit):
        raise ValueError(f'indexed graph, isotope or hydrogen prefix mismatch: {name}')
    counts['graph_verified'] += 1
    if row['outcome'] != 'ok':
        issues.append({'name': name, 'outcome': row['outcome'], 'stage': row.get('stage'), 'error': row.get('error')})
        continue
    confs, primary = row['conformers'], row['primary_count']
    if not 0 <= primary <= len(confs) <= 10 or len({c['candidate_index'] for c in confs}) != len(confs):
        raise ValueError(f'invalid prefix or candidate indices: {name}')
    atoms = [a for a in heavy.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    bonds = [b for b in heavy.GetBonds() if b.GetStereo() in (
        Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)]
    counts['molecules_with_declared_atoms'] += bool(atoms)
    counts['molecules_with_declared_bonds'] += bool(bonds)
    counts['conformers_without_declared_stereo'] += len(confs) if not (atoms or bonds) else 0
    counts['conformers_with_declared_stereo'] += len(confs) if atoms or bonds else 0
    rebuilt = probe.geometry.evaluate(ref, heavy, {'conformers': confs})
    for a, b in zip(confs, rebuilt):
        if (abs(a['crystal_rms'] - b['crystal_rms']) > 1e-7 or a['stereo'] != b['stereo']
            or a['close_heavy_pairs'] != b['close_heavy_pairs']):
            raise ValueError(f'crystal score or geometry differs: {name}')
        s = a['stereo']
        counts['stereo_violated'] += bool(s['violated_atoms'] or s['violated_bonds'])
        counts['stereo_unevaluable'] += bool(s['unevaluable_atoms'] or s['unevaluable_bonds'])
        counts['close_heavy'] += bool(a['close_heavy_pairs'])
        counts['status_zero'] += a['converged']
    recomputed_pairs = probe.pairwise_screen(heavy, confs, primary)
    if recomputed_pairs != row['pairwise_rms_violations']:
        raise ValueError(f'pairwise screening differs: {name}')
    if recomputed_pairs:
        pair_findings.append({'name': name, 'pairs': recomputed_pairs})
    counts['returned_conformers'] += len(confs)
    counts['additional_conformers'] += len(confs) - primary
    counts['inputs_with_additions'] += len(confs) > primary
    counts[f"force_field_{row['force_field']}"] += 1
    if confs:
        fill_best = min(c['crystal_rms'] for c in confs)
        counts['fill_within_1a'] += fill_best <= 1
        if primary:
            primary_best = min(c['crystal_rms'] for c in confs[:primary])
            counts['primary_within_1a'] += primary_best <= 1
            if primary_best > 1 and fill_best <= 1:
                gains.append(name)
    if expected['outcome'] == 'ok':
        ids = [expected['candidate_indices'][i] for i in expected['fill_indices']]
        scores = [expected['scores'][str(i)] for i in expected['fill_indices']]
        max_diff = (max((abs(a-b['crystal_rms']) for a, b in zip(scores, confs)), default=0.0)
                    if len(scores) == len(confs) else None)
        comparison = {'same_indices': ids == [c['candidate_index'] for c in confs],
                      'max_score_difference': max_diff,
                      'same_primary_count': primary == len(expected['primary_indices'])}
        if comparison != row.get('simulation_comparison'):
            raise ValueError(f'stored simulation comparison differs: {name}')
        if comparison['same_indices'] and comparison['same_primary_count'] and max_diff is not None and max_diff <= 1e-6:
            counts['matches_simulation'] += 1
        else:
            mismatches.append({'name': name, **comparison})
print(json.dumps({'counts': dict(sorted(counts.items())), 'issues': issues,
                  'gains': gains, 'simulation_mismatches': mismatches,
                  'pairwise_findings': pair_findings}, indent=2, sort_keys=True))
