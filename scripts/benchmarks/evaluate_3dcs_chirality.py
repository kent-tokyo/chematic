#!/usr/bin/env python3
"""Evaluate a preselected 3DCS set under the frozen stereochemistry protocol."""
import argparse
import gzip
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


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


GEO = load('openbind_geometry', 'scripts/benchmarks/audit_openbind_geometry.py')
VERSIONS = load('openbind_versions', 'scripts/benchmarks/probe_openbind_versions.py')
STEREO = load('stereo', 'scripts/validation/etdg_v4_sequential_differential.py')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def aligned_conformers(out, energy_scores):
    """Require every optimized conformer to have a status and energy entry."""
    return zip(out['optimized'], out['opt_status'], energy_scores, strict=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--worker', choices=('chematic', 'rdkit'))
    ap.add_argument('--job', type=Path)
    ap.add_argument('--selection', type=Path)
    ap.add_argument('--chematic-wheel', type=Path)
    ap.add_argument('--chematic-site', type=Path)
    ap.add_argument('--rdkit-wheel', type=Path)
    ap.add_argument('--rdkit-site', type=Path)
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    if args.worker:
        if args.job is None:
            ap.error('--worker requires --job')
        print(json.dumps(GEO.worker(args.worker, json.loads(args.job.read_text(encoding='utf-8')))))
        return
    if any(x is None for x in (args.selection, args.chematic_wheel, args.chematic_site,
                                args.rdkit_wheel, args.rdkit_site, args.output)):
        ap.error('selection, wheels, sites and output are required')
    if rdkit.__version__ != '2025.09.3' or not Path(rdkit.__file__).resolve().is_relative_to(args.rdkit_site.resolve()):
        raise ValueError('parent must load pinned RDKit 2025.09.3 from supplied site')
    RDLogger.DisableLog('rdApp.*')
    verified = {'chematic': GEO.OPENBIND.verify_wheel(args.chematic_wheel, args.chematic_site),
                'rdkit': VERSIONS.verify_wheel(args.rdkit_wheel, args.rdkit_site, VERSIONS.WHEEL_2025)}
    raw = args.selection.read_bytes()
    selection = json.loads(gzip.decompress(raw) if args.selection.suffix == '.gz' else raw)
    if selection['protocol_commit'] != '6939de7c7e50e1e6added18f259420a50e96e683' or len(selection['selected']) != 100:
        raise ValueError('unexpected selection or protocol')
    rows = []
    with tempfile.TemporaryDirectory(prefix='chematic-3dcs-eval-') as temp:
        job = Path(temp) / 'job.json'
        for selected in selection['selected']:
            source, smiles = selected['key'], selected['smiles']
            try:
                mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
                expected = STEREO.labels(mol)
                checks = GEO.GEOMETRY.prepare_geometry_checks(mol)
                angle_total = sum(a.GetDegree() * (a.GetDegree() - 1) // 2 for a in mol.GetAtoms())
                coverage = {'bonds': [len(checks[0]), mol.GetNumBonds()],
                            'angles': [len(checks[1]), angle_total], 'heavy_pairs': len(checks[2])}
            except (ValueError, RuntimeError, TypeError) as error:
                failure = {'outcome': 'preparation_error', 'error': type(error).__name__ + ': ' + str(error)[:300]}
                rows.append({'key': source, 'arms': {'chematic-1.3.3': failure, 'rdkit-2025.09.3': failure}})
                continue
            job.write_text(json.dumps({'smiles': smiles, 'confs': 5}), encoding='utf-8')
            arms = [('chematic-1.3.3', args.chematic_site), ('rdkit-2025.09.3', args.rdkit_site)]
            if len(rows) % 2:
                arms.reverse()
            entry = {'key': source, 'expected_stereo': expected, 'term_coverage': coverage, 'arms': {}}
            for name, site in arms:
                kind = 'rdkit' if name.startswith('rdkit') else 'chematic'
                env = dict(os.environ, PYTHONPATH=str(site.resolve()), RAYON_NUM_THREADS='1')
                try:
                    process = subprocess.run([sys.executable, '-s', __file__, '--worker', kind, '--job', str(job)],
                                             env=env, capture_output=True, text=True, timeout=45, check=False)
                except subprocess.TimeoutExpired:
                    entry['arms'][name] = {'outcome': 'timeout'}
                    continue
                if process.returncode:
                    entry['arms'][name] = {'outcome': 'worker_error', 'error': process.stderr[-500:]}
                    continue
                try:
                    out = json.loads(process.stdout)
                    if out['version'] != name.split('-', 1)[1]:
                        raise ValueError('version_mismatch')
                    if not out['embedded']:
                        entry['arms'][name] = {'outcome': 'embedding_failed'}
                        continue
                    if kind == 'chematic' and not GEO.GRAPH.candidate_graph(out['indexed_graph'], mol):
                        raise ValueError('indexed_graph_mismatch')
                    if len(out['optimized']) != len(out['opt_status']) or len(out['embedded']) != len(out['optimized']):
                        raise ValueError('conformer_status_count_mismatch')
                    energy_scores = GEO.GRADIENT.common_scores(smiles, out) if out['ff'] == 'MMFF94' else [None]*len(out['optimized'])
                    conformers = []
                    for coords, status, energy in aligned_conformers(out, energy_scores):
                        physical = GEO.GEOMETRY.check_geometry(coords, checks)
                        stereo = STEREO.stereo(expected, STEREO.inferred(mol, coords))
                        conformers.append({'status': status, 'stereo': stereo,
                                           'geometry': physical, 'common_mmff': energy if status == 0 else None})
                    entry['arms'][name] = {'outcome': 'ok', 'version': out['version'],
                                           'force_field': out['ff'], 'conformers': conformers}
                except (KeyError, ValueError, RuntimeError, OverflowError, TypeError) as error:
                    entry['arms'][name] = {'outcome': 'scoring_error', 'error': type(error).__name__ + ': ' + str(error)[:300]}
            rows.append(entry)
            if len(rows) % 10 == 0:
                print(f'evaluated {len(rows)}/100', flush=True)
    report = {'protocol_commit': '6939de7c7e50e1e6added18f259420a50e96e683',
              'selection_sha256': sha(raw), 'driver_sha256': sha(Path(__file__).read_bytes()),
              'worker_sha256': sha(Path(GEO.BENCH.__file__).read_bytes()),
              'geometry_sha256': sha(Path(GEO.GEOMETRY.__file__).read_bytes()),
              'energy_sha256': sha(Path(GEO.GRADIENT.__file__).read_bytes()),
              'graph_sha256': sha(Path(GEO.GRAPH.__file__).read_bytes()),
              'stereo_sha256': sha(Path(STEREO.__file__).read_bytes()), 'wheel_files_verified': verified,
              'candidate_wheel_sha256': GEO.OPENBIND.WHEEL_SHA, 'rdkit_wheel_sha256': VERSIONS.WHEEL_2025,
              'rdkit_version': rdkit.__version__, 'seed': 42, 'conformers': 5,
              'max_iterations': 1000, 'timeout_seconds': 45, 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
