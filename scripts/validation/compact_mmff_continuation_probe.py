#!/usr/bin/env python3
"""Compare a bounded continuation against RDKit on one exposed PDB ligand."""
import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import sys
import time
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

spec = importlib.util.spec_from_file_location('geometry_probe', 'scripts/validation/compact_fill_geometry_probe.py')
geometry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geometry)
SOURCE = Path('benchmarks/2026-12-07-compact-fill-full-source/rows.jsonl.gz')
SDF = Path('validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf')
NAME = '29IA_A1J2Q'
EXPECTED_CHEMATIC = '831b2d14c7b8ab1a58fa235291a476a31cc598593f268c044c8853b485dc0c00'
EXPECTED_RDKIT = '94a639de8f7ef752db930971e6b5eb1f096dead39a339194d0f717dfd48a4664'


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def max_gradient(values):
    return max(abs(x) for row in values for x in row)


def flat(values):
    return tuple(x for row in values for x in row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if any(os.environ.get(k) != '1' for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')):
        parser.error('set RAYON_NUM_THREADS, OMP_NUM_THREADS and OPENBLAS_NUM_THREADS to 1')
    extension = next(Path(chematic.__file__).parent.glob('*.so'))
    if sha(extension) != EXPECTED_CHEMATIC or sha(rdBase.__file__) != EXPECTED_RDKIT:
        parser.error('loaded binaries do not match the pinned wheels')
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(SOURCE, 'rt') as stream:
        source = [json.loads(line) for line in stream]
    previous = next(row for row in source[1:] if row['name'] == NAME)
    refs = [r for r in Chem.SDMolSupplier(str(SDF)) if r is not None and r.GetProp('_Name') == NAME]
    if len(refs) != 1 or previous['outcome'] != 'ok' or previous['force_field'] != 'MMFF94':
        raise ValueError('reference or source result missing')
    ref, smiles = refs[0], previous['smiles']
    if smiles != ref.GetProp('smiles'):
        raise ValueError('SMILES mismatch')
    heavy = Chem.MolFromSmiles(smiles)
    rm = Chem.AddHs(heavy)
    cm = chematic.from_smiles(smiles).add_hydrogens()
    if not geometry.verify_indexed_graph(cm, rm):
        raise ValueError('indexed graph, charge, bond order or isotope mismatch')
    if not AllChem.MMFFHasAllMoleculeParams(rm):
        raise ValueError('RDKit MMFF parameters unavailable')
    starts = cm.rdkit_embed_multiple_confs(50, random_seed=42)
    if len(starts) != 50:
        raise ValueError('not all requested starting conformers embedded')
    for coordinates in starts:
        c = Chem.Conformer(rm.GetNumAtoms())
        for i, p in enumerate(coordinates):
            c.SetAtomPosition(i, p)
        rm.AddConformer(c, assignId=True)
    props = AllChem.MMFFGetMoleculeProperties(rm)
    oracle = AllChem.MMFFGetMoleculeForceField(rm, props, confId=0, nonBondedThresh=100.0,
                                               ignoreInterfragInteractions=True)
    field = cm.mmff_force_field(starts[0], non_bonded_thresh=100.0)
    t = time.perf_counter()
    original = cm.compact_conformer_ensemble(50, candidates=50, rms_threshold=0.0, random_seed=42, max_iters=500)
    first_s = time.perf_counter() - t
    by_index = {c['candidate_index']: c for c in original['conformers']}
    if len(by_index) != 50 or original['force_field'] != 'MMFF94':
        raise ValueError('original candidate set incomplete')
    for entry in previous['conformers']:
        c = by_index[entry['candidate_index']]
        if c['coordinates'] != entry['coordinates'] or c['energy'] != entry['energy'] or c['converged'] != entry['converged']:
            raise ValueError('selected baseline differs from the previous source run')
    results = []
    t = time.perf_counter()
    for index in range(50):
        before = by_index[index]
        field.set_positions_(before['coordinates'])
        energy, gradient = field.energy(), field.gradient()
        if abs(energy - before['energy']) > 1e-8:
            raise ValueError('prepared source field does not reproduce baseline energy')
        row = {'index': index, 'initial_coordinates': starts[index], 'before': before,
               'before_max_gradient': max_gradient(gradient),
               'rdkit_energy_at_before': oracle.CalcEnergy(flat(before['coordinates'])),
               'rdkit_max_gradient_at_before': max(map(abs, oracle.CalcGrad(flat(before['coordinates']))))}
        if before['converged']:
            row['retry'] = {'attempted': False, 'status': 0, 'energy': energy,
                            'coordinates': before['coordinates'], 'max_gradient': max_gradient(gradient)}
        else:
            try:
                status, _ = field.minimize_(max_iters=500)
                coords = field.positions
                row['retry'] = {'attempted': True, 'status': status, 'energy': field.energy(),
                                'coordinates': coords, 'max_gradient': max_gradient(field.gradient()),
                                'rdkit_energy': oracle.CalcEnergy(flat(coords)),
                                'rdkit_max_gradient': max(map(abs, oracle.CalcGrad(flat(coords))))}
            except Exception as exc:
                row['retry'] = {'attempted': True, 'error': f'{type(exc).__name__}: {exc}'}
        results.append(row)
    retry_s = time.perf_counter() - t
    t = time.perf_counter()
    for index, row in enumerate(results):
        field.set_positions_(starts[index])
        try:
            status, _ = field.minimize_(max_iters=1000)
            coords = field.positions
            row['source_1000'] = {'status': status, 'coordinates': coords, 'energy': field.energy(),
                                  'max_gradient': max_gradient(field.gradient()),
                                  'rdkit_energy': oracle.CalcEnergy(flat(coords)),
                                  'rdkit_max_gradient': max(map(abs, oracle.CalcGrad(flat(coords))))}
        except Exception as exc:
            row['source_1000'] = {'error': f'{type(exc).__name__}: {exc}'}
    source_1000_s = time.perf_counter() - t
    rdkit_500_mol = Chem.Mol(rm)
    t = time.perf_counter()
    rd_results_500 = AllChem.MMFFOptimizeMoleculeConfs(rdkit_500_mol, numThreads=1, maxIters=500,
                                                        nonBondedThresh=100.0, ignoreInterfragInteractions=True)
    rdkit_500_s = time.perf_counter() - t
    t = time.perf_counter()
    rd_results = AllChem.MMFFOptimizeMoleculeConfs(rm, numThreads=1, maxIters=1000,
                                                    nonBondedThresh=100.0, ignoreInterfragInteractions=True)
    rdkit_s = time.perf_counter() - t
    if len(rd_results) != 50 or len(rd_results_500) != 50:
        raise ValueError('RDKit did not return all candidates')
    for index, row in enumerate(results):
        for stage, mol, batch in (('rdkit_500', rdkit_500_mol, rd_results_500), ('rdkit_1000', rm, rd_results)):
            status, energy = batch[index]
            coords = mol.GetConformer(index).GetPositions().tolist()
            row[stage] = {'status': status, 'cached_energy': energy, 'coordinates': coords,
                          'energy_at_coordinates': oracle.CalcEnergy(flat(coords)),
                          'max_gradient_at_coordinates': max(map(abs, oracle.CalcGrad(flat(coords))))}
    for row in results:
        for stage in ('before', 'retry', 'source_1000', 'rdkit_500', 'rdkit_1000'):
            entry = row[stage]
            if 'coordinates' not in entry:
                continue
            score_input = {'conformers': [{'candidate_index': row['index'], 'coordinates': entry['coordinates'],
                                           'energy': entry.get('energy', entry.get('energy_at_coordinates')),
                                           'converged': entry.get('converged', entry.get('status') == 0)}]}
            entry['screen'] = geometry.evaluate(ref, heavy, score_input)[0]
            entry['screen'].pop('coordinates')
    metadata = {'source_revision': 'a11889f319f74bb52f64dee2b22c642978fc23a8', 'name': NAME,
                'script_sha256': sha(__file__), 'source_sha256': sha(SOURCE), 'sdf_sha256': sha(SDF),
                'geometry_probe_sha256': sha(geometry.__file__), 'extension_sha256': sha(extension),
                'rdkit_extension_sha256': sha(rdBase.__file__), 'python': sys.version,
                'platform': platform.platform(), 'seed': 42, 'first_iters': 500, 'retry_iters': 500,
                'rdkit_iters': [500, 1000], 'first_s': first_s, 'retry_s': retry_s,
                'source_1000_s': source_1000_s, 'rdkit_500_s': rdkit_500_s, 'rdkit_1000_s': rdkit_s,
                'note': 'timings include different work and are not a speed comparison'}
    args.output.write_text(json.dumps({'metadata': metadata, 'smiles': smiles, 'candidates': results},
                                      indent=2, allow_nan=False) + '\n')
    print(f'{NAME}: {len(results)} candidates')


if __name__ == '__main__':
    main()
