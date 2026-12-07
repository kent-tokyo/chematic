#!/usr/bin/env python3
"""Recompute one exposed PDB continuation diagnostic from stored coordinates."""
import collections
import gzip
import importlib.util
import json
import sys
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

spec = importlib.util.spec_from_file_location('continuation_probe', 'scripts/validation/compact_mmff_continuation_probe.py')
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)
path = Path(sys.argv[1])
with (gzip.open(path, 'rt') if path.suffix == '.gz' else open(path)) as stream:
    data = json.load(stream)
meta, candidates = data['metadata'], data['candidates']
extension = next(Path(probe.chematic.__file__).parent.glob('*.so'))
if (meta['source_sha256'] != probe.sha(probe.SOURCE) or meta['sdf_sha256'] != probe.sha(probe.SDF)
    or meta['script_sha256'] != probe.sha(probe.__file__) or meta['geometry_probe_sha256'] != probe.sha(probe.geometry.__file__)
    or meta['extension_sha256'] != probe.sha(extension) or meta['extension_sha256'] != probe.EXPECTED_CHEMATIC
    or meta['rdkit_extension_sha256'] != probe.sha(rdBase.__file__) or meta['rdkit_extension_sha256'] != probe.EXPECTED_RDKIT):
    raise ValueError('source, data, scorer or binary provenance differs')
if (meta['source_revision'] != 'a11889f319f74bb52f64dee2b22c642978fc23a8'
    or (meta['seed'], meta['first_iters'], meta['retry_iters'], meta['rdkit_iters']) != (42, 500, 500, [500, 1000])):
    raise ValueError('candidate revision or optimization budget differs')
with gzip.open(probe.SOURCE, 'rt') as f:
    prior = [json.loads(line) for line in f]
if (len(prior) != 301 or prior[0]['extension_sha256'] != meta['extension_sha256']
    or prior[0]['sdf_sha256'] != meta['sdf_sha256']
    or prior[0]['stereo_verifier_sha256'] != probe.sha(probe.geometry.platinum_stereo_strict.__file__)):
    raise ValueError('previous corpus or stereo verifier provenance differs')
previous = next(r for r in prior[1:] if r['name'] == probe.NAME)
refs = [m for m in Chem.SDMolSupplier(str(probe.SDF)) if m is not None and m.GetProp('_Name') == probe.NAME]
if len(refs) != 1 or data['smiles'] != previous['smiles'] or refs[0].GetProp('smiles') != data['smiles']:
    raise ValueError('reference identity differs')
if len(candidates) != 50 or [r['index'] for r in candidates] != list(range(50)):
    raise ValueError('candidate count or order differs')
heavy = Chem.MolFromSmiles(data['smiles'])
rm = Chem.AddHs(heavy)
cm = probe.chematic.from_smiles(data['smiles']).add_hydrogens()
if not probe.geometry.verify_indexed_graph(cm, rm):
    raise ValueError('indexed graph differs')
for row in candidates:
    c = Chem.Conformer(rm.GetNumAtoms())
    for i, point in enumerate(row['initial_coordinates']):
        c.SetAtomPosition(i, point)
    rm.AddConformer(c, assignId=True)
source_field = cm.mmff_force_field(candidates[0]['initial_coordinates'], non_bonded_thresh=100.0)
oracle = AllChem.MMFFGetMoleculeForceField(rm, AllChem.MMFFGetMoleculeProperties(rm), confId=0,
                                           nonBondedThresh=100.0, ignoreInterfragInteractions=True)
by_index = {r['index']: r for r in candidates}
for entry in previous['conformers']:
    actual = by_index[entry['candidate_index']]['before']
    if any(actual[k] != entry[k] for k in ('coordinates', 'energy', 'converged', 'candidate_index')):
        raise ValueError('previous primary/fill output differs')
counts, flags = {}, collections.Counter()
max_energy_gap = 0.0
max_gradient_gap = 0.0
stages = ('before', 'retry', 'source_1000', 'rdkit_500', 'rdkit_1000')
for stage in stages:
    counts[stage] = collections.Counter()
    for row in candidates:
        entry = row[stage]
        if 'error' in entry:
            counts[stage]['error'] += 1
            continue
        status = int(not entry['converged']) if stage == 'before' else entry['status']
        counts[stage][f'status_{status}'] += 1
        coords = entry['coordinates']
        source_field.set_positions_(coords)
        energy, grad = source_field.energy(), probe.max_gradient(source_field.gradient())
        oracle_energy = oracle.CalcEnergy(probe.flat(coords))
        oracle_grad = max(map(abs, oracle.CalcGrad(probe.flat(coords))))
        max_energy_gap = max(max_energy_gap, abs(energy - oracle_energy))
        max_gradient_gap = max(max_gradient_gap, abs(grad - oracle_grad))
        stored_energy = entry.get('energy', entry.get('energy_at_coordinates'))
        if abs(energy - stored_energy) > 1e-8:
            raise ValueError(f"energy at returned coordinates differs: {stage}/{row['index']}")
        if stage == 'before':
            stored_grad = row['before_max_gradient']
            if (abs(oracle_energy - row['rdkit_energy_at_before']) > 1e-8
                or abs(oracle_grad - row['rdkit_max_gradient_at_before']) > 1e-8):
                raise ValueError(f"RDKit baseline diagnostic differs: {row['index']}")
        else:
            stored_grad = entry.get('max_gradient', entry.get('max_gradient_at_coordinates'))
            if 'rdkit_energy' in entry and (abs(oracle_energy - entry['rdkit_energy']) > 1e-8
                or abs(oracle_grad - entry['rdkit_max_gradient']) > 1e-8):
                raise ValueError(f"RDKit returned-coordinate diagnostic differs: {stage}/{row['index']}")
        if abs(grad - stored_grad) > 1e-8:
            raise ValueError(f"gradient at returned coordinates differs: {stage}/{row['index']}")
        if stage == 'retry':
            counts[stage]['attempted'] += entry['attempted']
        conformer = {'candidate_index': row['index'], 'coordinates': coords,
                     'energy': stored_energy, 'converged': status == 0}
        screened = probe.geometry.evaluate(refs[0], heavy, {'conformers': [conformer]})[0]
        screened.pop('coordinates')
        if screened != entry['screen']:
            raise ValueError(f"score or geometry screen differs: {stage}/{row['index']}")
        s = screened['stereo']
        flags[(stage, 'violated')] += bool(s['violated_atoms'] or s['violated_bonds'])
        flags[(stage, 'unevaluable')] += bool(s['unevaluable_atoms'] or s['unevaluable_bonds'])
        flags[(stage, 'close_heavy')] += bool(screened['close_heavy_pairs'])
        counts[stage]['within_1a'] += screened['crystal_rms'] <= 1
        if stage == 'retry' and entry.get('attempted') and energy > row['before']['energy'] + 1e-8:
            flags[(stage, 'energy_increase')] += 1
status_500 = sum((not row['before']['converged']) != (row['rdkit_500']['status'] != 0) for row in candidates)
status_1000 = sum((row['source_1000'].get('status') != 0) != (row['rdkit_1000']['status'] != 0) for row in candidates)
output = {'candidate_count': len(candidates), 'counts': {s: dict(sorted(c.items())) for s, c in counts.items()},
          'flags': {s: {k: flags[(s, k)] for k in ('violated', 'unevaluable', 'close_heavy')}
                    for s in stages}, 'retry_energy_increases': flags[('retry', 'energy_increase')],
          'status_mismatches_500': status_500, 'status_mismatches_1000': status_1000,
          'same_coordinate_max_energy_gap': max_energy_gap, 'same_coordinate_max_gradient_gap': max_gradient_gap}
print(json.dumps(output, indent=2, sort_keys=True))
