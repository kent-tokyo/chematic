#!/usr/bin/env python3
"""Post-hoc shared-MMFF gradient diagnostic for the OpenBind evaluation.

This reruns the five-conformer, 1,000-iteration diagnostic. RDKit's MMFF94
energy and Cartesian gradient are evaluated on both implementations' final
coordinates. A small gradient is evidence only for this potential, atom order,
and calculation, not general conformer or experimental correctness.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / 'validation/results/openbind-3d-2026-12-09/results.json'
POSTHOC = ROOT / 'validation/results/openbind-3d-2026-12-09/posthoc-1000.json'


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BENCH = load('published_3d', 'scripts/benchmarks/bench_published_3d_unseen.py')
OPENBIND = load('openbind', 'scripts/benchmarks/bench_openbind_frozen.py')


def digest(data):
    return hashlib.sha256(data).hexdigest()


def common_scores(smiles, output):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
    if props is None:
        raise ValueError('MMFF94 parameters unavailable')
    conformers = output['optimized']
    statuses = output['opt_status']
    if len(conformers) != len(statuses):
        raise ValueError('coordinates and status counts differ')
    scores = []
    for coords, status in zip(conformers, statuses):
        if len(coords) != mol.GetNumAtoms():
            raise ValueError('coordinate atom count mismatch')
        conf = Chem.Conformer(mol.GetNumAtoms())
        for i, xyz in enumerate(coords):
            if len(xyz) != 3 or not all(math.isfinite(x) for x in xyz):
                raise ValueError('invalid coordinate')
            conf.SetAtomPosition(i, xyz)
        mol.RemoveAllConformers()
        mol.AddConformer(conf)
        ff = AllChem.MMFFGetMoleculeForceField(mol, props)
        energy = ff.CalcEnergy()
        gradient = ff.CalcGrad()
        if len(gradient) != 3 * mol.GetNumAtoms() or not all(math.isfinite(x) for x in gradient):
            raise ValueError('invalid MMFF gradient')
        if not math.isfinite(energy):
            raise ValueError('non-finite MMFF energy')
        scores.append({'status': status, 'energy_kcal_mol': energy,
                       'gradient_l2_kcal_mol_angstrom': math.sqrt(sum(x*x for x in gradient)),
                       'gradient_max_component_kcal_mol_angstrom': max(map(abs, gradient), default=0.0)})
    return scores


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--worker', choices=('chematic', 'rdkit'))
    ap.add_argument('--job', type=Path)
    ap.add_argument('--wheel', type=Path)
    ap.add_argument('--chematic-site', type=Path)
    ap.add_argument('--rdkit-site', type=Path)
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    if args.worker:
        if args.job is None:
            ap.error('--worker requires --job')
        BENCH.ITERS = 1000
        print(json.dumps(BENCH.worker(args.worker, json.loads(args.job.read_text(encoding='utf-8')))))
        return
    if any(x is None for x in (args.wheel, args.chematic_site, args.rdkit_site, args.output)):
        ap.error('wheel, both sites and output are required')
    if rdkit.__version__ != '2025.09.3':
        raise SystemExit('RDKit 2025.09.3 is required')
    RDLogger.DisableLog('rdApp.*')
    verified = OPENBIND.verify_wheel(args.wheel, args.chematic_site)
    baseline_bytes = BASELINE.read_bytes()
    baseline = json.loads(baseline_bytes)
    posthoc_bytes = POSTHOC.read_bytes()
    posthoc = json.loads(posthoc_bytes)
    if baseline['protocol_commit'] != 'e7b206e1' or len(baseline['rows']) != 76:
        raise ValueError('unexpected frozen baseline')
    if posthoc['baseline_sha256'] != digest(baseline_bytes) or len(posthoc['rows']) != 76:
        raise ValueError('unexpected post-hoc diagnostic')
    exposure_bytes = OPENBIND.EXPOSURE.read_bytes()
    if digest(exposure_bytes) != baseline['exposure_sha256']:
        raise ValueError('unexpected exposure report')
    for entry in json.loads(exposure_bytes)['inputs']:
        if digest((OPENBIND.SOURCE / entry['name']).read_bytes()) != entry['sha256']:
            raise ValueError('unexpected source SDF')
    prior = {row['source']: row for row in posthoc['rows']}
    rows = []
    with tempfile.TemporaryDirectory(prefix='chematic-openbind-gradient-') as temp:
        job = Path(temp) / 'job.json'
        for row in baseline['rows']:
            source, smiles = row['source'], row['scored_smiles']
            if source not in prior:
                raise ValueError('missing prior source')
            job.write_text(json.dumps({'smiles': smiles, 'confs': 5}), encoding='utf-8')
            item = {'source': source, 'arms': {}}
            arms = [('chematic-1.3.3', args.chematic_site), ('rdkit-2025.09.3', args.rdkit_site)]
            if len(rows) % 2:
                arms.reverse()
            for name, site in arms:
                kind = 'rdkit' if name.startswith('rdkit') else 'chematic'
                env = dict(os.environ, PYTHONPATH=str(site.resolve()), RAYON_NUM_THREADS='1')
                proc = subprocess.run([sys.executable, '-s', __file__, '--worker', kind, '--job', str(job)],
                                      env=env, capture_output=True, text=True, timeout=45, check=True)
                output = json.loads(proc.stdout)
                if output['version'] != name.split('-', 1)[1] or output['ff'] != 'MMFF94':
                    raise ValueError(f'unexpected worker version or force field: {source} {name}')
                scored = common_scores(smiles, output)
                if len(scored) != 5:
                    raise ValueError(f'unexpected conformer count: {source} {name}')
                prior_min = prior[source]['arms'][name]['rdkit_mmff94_converged_min_kcal_mol']
                converged_energies = [x['energy_kcal_mol'] for x in scored if x['status'] == 0]
                if not converged_energies or abs(min(converged_energies) - prior_min) > 1e-7:
                    raise ValueError(f'prior energy not reproduced: {source} {name}')
                item['arms'][name] = scored
            rows.append(item)
            if len(rows) % 10 == 0:
                print(f'{len(rows)}/76 molecules', flush=True)
    report = {'scope': 'post-hoc repeat of exposed 76-molecule diagnostic; not an independent holdout',
              'baseline_sha256': digest(baseline_bytes), 'posthoc_1000_sha256': digest(posthoc_bytes),
              'driver_sha256': digest(Path(__file__).read_bytes()),
              'scorer_sha256': digest(Path(BENCH.__file__).read_bytes()),
              'wheel_sha256': OPENBIND.WHEEL_SHA, 'wheel_files_verified': verified,
              'rdkit': rdkit.__version__, 'iterations': 1000, 'seed': 42, 'conformers': 5,
              'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
