#!/usr/bin/env python3
"""Post-hoc 1000-iteration OpenBind diagnostic; not the frozen protocol."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import rdkit
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[2]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BENCH = load('published_3d', 'scripts/benchmarks/bench_published_3d_unseen.py')
OPENBIND = load('openbind', 'scripts/benchmarks/bench_openbind_frozen.py')
BASELINE = ROOT / 'validation/results/openbind-3d-2026-12-09/results.json'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--worker', choices=('chematic', 'rdkit'))
    ap.add_argument('--job', type=Path)
    ap.add_argument('--wheel', type=Path)
    ap.add_argument('--chematic-site', type=Path)
    ap.add_argument('--rdkit-site', type=Path)
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    if args.worker:
        BENCH.ITERS = 1000
        print(json.dumps(BENCH.worker(args.worker, json.loads(args.job.read_text(encoding='utf-8')))))
        return
    if any(x is None for x in (args.wheel, args.chematic_site, args.rdkit_site, args.output)):
        ap.error('wheel, both sites and output are required')
    if rdkit.__version__ != '2025.09.3':
        raise SystemExit('RDKit 2025.09.3 is required')
    RDLogger.DisableLog('rdApp.*')
    verified = OPENBIND.verify_wheel(args.wheel, args.chematic_site)
    raw = BASELINE.read_bytes()
    baseline = json.loads(raw)
    if baseline['protocol_commit'] != 'e7b206e1' or len(baseline['rows']) != 76:
        raise ValueError('unexpected frozen baseline')
    exposure_bytes = OPENBIND.EXPOSURE.read_bytes()
    if sha(exposure_bytes) != baseline['exposure_sha256']:
        raise ValueError('exposure report differs from the baseline')
    exposure = json.loads(exposure_bytes)
    for item in exposure['inputs']:
        if sha((OPENBIND.SOURCE / item['name']).read_bytes()) != item['sha256']:
            raise ValueError(f"input hash differs from baseline: {item['name']}")
    expected = {row['source']: row for row in baseline['rows']}
    rows = []
    with tempfile.TemporaryDirectory(prefix='chematic-iterations-') as temp:
        job = Path(temp) / 'job.json'
        for filename in ('xtal-76.sdf', 'xtal-32.sdf'):
            for idx, mol in enumerate(Chem.SDMolSupplier(str(OPENBIND.SOURCE / filename), removeHs=False)):
                source = f'{filename}#{idx}'
                if source not in expected:
                    continue
                item = expected[source]
                row = OPENBIND.prepare(mol, source)
                if row['smiles'] != item['scored_smiles']:
                    raise ValueError(f'baseline identity mismatch: {source}')
                # Constrained embedding is outside this iteration diagnostic.
                row['core'] = row['core_block'] = None
                job.write_text(json.dumps({'smiles': row['smiles'], 'confs': 5}), encoding='utf-8')
                entry = {'source': source, 'arms': {}}
                arms = [('chematic-1.3.3', args.chematic_site), ('rdkit-2025.09.3', args.rdkit_site)]
                if len(rows) % 2:
                    arms.reverse()
                for name, site in arms:
                    kind = 'rdkit' if name.startswith('rdkit') else 'chematic'
                    env = dict(os.environ, PYTHONPATH=str(site.resolve()), RAYON_NUM_THREADS='1')
                    start = time.perf_counter()
                    try:
                        proc = subprocess.run([sys.executable, '-s', __file__, '--worker', kind, '--job', str(job)],
                                              env=env, capture_output=True, text=True, timeout=45, check=False)
                    except subprocess.TimeoutExpired:
                        entry['arms'][name] = {'outcome': 'timeout'}
                        continue
                    if proc.returncode:
                        entry['arms'][name] = {'outcome': 'error', 'error': proc.stderr[-500:]}
                        continue
                    out = json.loads(proc.stdout)
                    result = {'outcome': 'ok' if out['embedded'] else 'embedding_failed',
                              'version': out['version'], 'wall_s': time.perf_counter() - start}
                    if out['embedded']:
                        try:
                            result.update(BENCH.score(row, out))
                        except (ValueError, RuntimeError, OverflowError) as exc:
                            result['scoring_error'] = str(exc)
                    entry['arms'][name] = result
                rows.append(entry)
                if len(rows) % 10 == 0:
                    print(f'{len(rows)} / 76 post-hoc records', flush=True)
    if len(rows) != len(expected):
        raise ValueError('not all baseline records were found')
    report = {'scope': 'post-hoc diagnostic: 1000 iterations selected after baseline results and first-three preflight',
              'baseline_sha256': sha(raw), 'driver_sha256': sha(Path(__file__).read_bytes()),
              'scorer_sha256': sha(Path(BENCH.__file__).read_bytes()),
              'wheel_sha256': OPENBIND.WHEEL_SHA, 'wheel_files_verified': verified,
              'rdkit': rdkit.__version__, 'iterations': 1000, 'seed': 42, 'conformers': 5,
              'timeout_seconds_per_arm': 45, 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
