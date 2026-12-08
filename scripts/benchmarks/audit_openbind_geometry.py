#!/usr/bin/env python3
"""Post-hoc UFF-based geometry screen for the exposed OpenBind diagnostic.

Uses the existing loose bond/angle/van-der-Waals checks in platinum_geometry;
this is not PoseBusters and is not an independent holdout or proof of chemical
correctness. Both implementation outputs are scored by the same RDKit build.
"""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import rdkit
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / 'validation/results/openbind-3d-2026-12-09/results.json'
POSTHOC = ROOT / 'validation/results/openbind-3d-2026-12-09/posthoc-1000.json'


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GRADIENT = load('gradient', 'scripts/benchmarks/measure_openbind_gradients.py')
GEOMETRY = load('geometry', 'scripts/benchmarks/platinum_geometry.py')
GRAPH = load('graph_comparison', 'benchmarks/2026-12-06-posebusters-exposed-v4/compare.py')
BENCH = GRADIENT.BENCH
OPENBIND = GRADIENT.OPENBIND


def sha(data):
    return hashlib.sha256(data).hexdigest()


def worker(kind, job):
    BENCH.ITERS = 1000
    output = BENCH.worker(kind, job)
    if kind == 'chematic':
        import chematic
        mol = chematic.from_smiles(job['smiles']).add_hydrogens()
        output['indexed_graph'] = {'molblock': mol.to_mol_block(),
                                   'atom_table': mol.atom_table,
                                   'bond_table': mol.bond_table}
    return output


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
            ap.error('worker requires job')
        print(json.dumps(worker(args.worker, json.loads(args.job.read_text(encoding='utf-8')))))
        return
    if any(x is None for x in (args.wheel, args.chematic_site, args.rdkit_site, args.output)):
        ap.error('wheel, both sites and output are required')
    if rdkit.__version__ != '2025.09.3':
        raise ValueError('requires RDKit 2025.09.3')
    RDLogger.DisableLog('rdApp.*')
    verified = OPENBIND.verify_wheel(args.wheel, args.chematic_site)
    raw, prior_raw = BASELINE.read_bytes(), POSTHOC.read_bytes()
    baseline, prior = json.loads(raw), json.loads(prior_raw)
    if baseline['protocol_commit'] != 'e7b206e1' or len(baseline['rows']) != 76:
        raise ValueError('unexpected baseline')
    if prior['baseline_sha256'] != sha(raw) or len(prior['rows']) != 76:
        raise ValueError('unexpected prior result')
    exposure = OPENBIND.EXPOSURE.read_bytes()
    if sha(exposure) != baseline['exposure_sha256']:
        raise ValueError('exposure report mismatch')
    for item in json.loads(exposure)['inputs']:
        if sha((OPENBIND.SOURCE / item['name']).read_bytes()) != item['sha256']:
            raise ValueError('source SDF mismatch')
    previous = {r['source']: r for r in prior['rows']}
    rows = []
    with tempfile.TemporaryDirectory(prefix='chematic-openbind-geometry-') as temp:
        job = Path(temp) / 'job.json'
        for row in baseline['rows']:
            source, smiles = row['source'], row['scored_smiles']
            if source not in previous:
                raise ValueError('prior source missing')
            mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
            checks = GEOMETRY.prepare_geometry_checks(mol)
            expected_angles = sum(atom.GetDegree() * (atom.GetDegree() - 1) // 2 for atom in mol.GetAtoms())
            if len(checks[0]) != mol.GetNumBonds() or len(checks[1]) != expected_angles:
                raise ValueError(f'incomplete UFF bond or angle coverage: {source}')
            job.write_text(json.dumps({'smiles': smiles, 'confs': 5}), encoding='utf-8')
            arms = [('chematic-1.3.3', args.chematic_site), ('rdkit-2025.09.3', args.rdkit_site)]
            if len(rows) % 2:
                arms.reverse()
            entry = {'source': source, 'arms': {}}
            for name, site in arms:
                kind = 'rdkit' if name.startswith('rdkit') else 'chematic'
                env = dict(os.environ, PYTHONPATH=str(site.resolve()), RAYON_NUM_THREADS='1')
                proc = subprocess.run([sys.executable, '-s', __file__, '--worker', kind, '--job', str(job)],
                                      env=env, capture_output=True, text=True, timeout=45, check=True)
                output = json.loads(proc.stdout)
                if output['version'] != name.split('-', 1)[1] or output['ff'] != 'MMFF94':
                    raise ValueError('unexpected worker version or force field')
                if kind == 'chematic' and not GRAPH.candidate_graph(output['indexed_graph'], mol):
                    raise ValueError(f'candidate indexed graph mismatch: {source}')
                scored = GRADIENT.common_scores(smiles, output)
                if len(scored) != 5:
                    raise ValueError('unexpected conformer count')
                energies = [s['energy_kcal_mol'] for s in scored if s['status'] == 0]
                prior_energy = previous[source]['arms'][name]['rdkit_mmff94_converged_min_kcal_mol']
                if not energies or abs(min(energies) - prior_energy) > 1e-7:
                    raise ValueError(f'prior energy not reproduced: {source} {name}')
                entry['arms'][name] = [GEOMETRY.check_geometry(coords, checks) for coords in output['optimized']]
            rows.append(entry)
            if len(rows) % 10 == 0:
                print(f'{len(rows)}/76 molecules', flush=True)
    report = {'scope': 'post-hoc UFF and van-der-Waals geometry screen on 76 exposed related molecules',
              'baseline_sha256': sha(raw), 'posthoc_1000_sha256': sha(prior_raw),
              'driver_sha256': sha(Path(__file__).read_bytes()),
              'geometry_sha256': sha(Path(GEOMETRY.__file__).read_bytes()),
              'energy_scorer_sha256': sha(Path(GRADIENT.__file__).read_bytes()),
              'indexed_graph_checker_sha256': sha(Path(GRAPH.__file__).read_bytes()),
              'worker_sha256': sha(Path(BENCH.__file__).read_bytes()),
              'wheel_sha256': OPENBIND.WHEEL_SHA, 'wheel_files_verified': verified,
              'rdkit': rdkit.__version__, 'iterations': 1000, 'seed': 42, 'conformers': 5,
              'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
