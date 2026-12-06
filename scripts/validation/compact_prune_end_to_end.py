#!/usr/bin/env python3
"""Compare old and new source builds on exposed PDB inputs in fresh workers."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def worker(smiles):
    import chematic
    import time
    opts = dict(max_conformers=10, candidates=50, rms_threshold=1.0,
                fill_rms_threshold=0.5, random_seed=42, max_iters=500)
    chematic.from_smiles('CCO').add_hydrogens().compact_conformer_ensemble_with_fill(
        2, candidates=2, random_seed=42, max_iters=10)
    molecule = chematic.from_smiles(smiles).add_hydrogens()
    results, times = [], []
    for _ in range(2):
        start = time.perf_counter_ns()
        result = molecule.compact_conformer_ensemble_with_fill(**opts)
        times.append(time.perf_counter_ns() - start)
        results.append(result)
    return {'extension_sha256': sha(chematic.chematic.__file__), 'results': results, 'elapsed_ns': times}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--candidate', type=Path, required=True)
    args = parser.parse_args()
    inputs = json.loads(gzip.decompress(args.fixture.read_bytes()))['rows']
    if len(inputs) != 16 or len({row['name'] for row in inputs}) != 16:
        parser.error('expected 16 unique input molecules')

    def run(root, smiles):
        env = dict(os.environ, PYTHONPATH=str(root), RAYON_NUM_THREADS='1',
                   OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        try:
            process = subprocess.run([sys.executable, '-s', __file__, '--worker', smiles],
                                     capture_output=True, text=True, timeout=120, env=env)
        except subprocess.TimeoutExpired:
            return {'error': 'timeout'}
        if process.returncode:
            return {'error': f'worker exit {process.returncode}: {process.stderr[-1000:]}'}
        try:
            return json.loads(process.stdout)
        except json.JSONDecodeError:
            return {'error': 'invalid worker output'}

    rows = []
    for index, row in enumerate(inputs):
        roots = [('baseline', args.baseline), ('candidate', args.candidate)]
        if index % 2:
            roots.reverse()
        arms = {name: run(root, row['smiles']) for name, root in roots}
        output = {'name': row['name']}
        if any('error' in arm for arm in arms.values()):
            output['error'] = {k: v.get('error') for k, v in arms.items() if 'error' in v}
        else:
            base, candidate = arms['baseline'], arms['candidate']
            all_results = base['results'] + candidate['results']
            output.update({'baseline_extension_sha256': base['extension_sha256'],
                           'candidate_extension_sha256': candidate['extension_sha256'],
                           'baseline_ns': base['elapsed_ns'], 'candidate_ns': candidate['elapsed_ns'],
                           'baseline_results': base['results'], 'candidate_results': candidate['results'],
                           'all_outputs_exact': all(result == all_results[0] for result in all_results),
                           'primary_count': all_results[0]['primary_count'],
                           'candidate_indices': [x['candidate_index'] for x in all_results[0]['conformers']],
                           'result_sha256': hashlib.sha256(json.dumps(all_results[0], sort_keys=True,
                                                                    separators=(',', ':')).encode()).hexdigest()})
        rows.append(output)
        print(f'{index + 1}/16 {row["name"]}', file=sys.stderr, flush=True)
    result = {'fixture_sha256': sha(args.fixture), 'script_sha256': sha(__file__),
              'python': sys.version, 'platform': platform.platform(), 'seed': 42,
              'candidates': 50, 'max_conformers': 10, 'max_iters': 500,
              'thresholds': [1.0, 0.5], 'repeats': 2, 'timeout_seconds': 120,
              'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'exact': sum(bool(r.get('all_outputs_exact')) for r in rows),
                      'errors': sum('error' in r for r in rows)}))
    if any('error' in r or not r.get('all_outputs_exact') for r in rows):
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        print(json.dumps(worker(sys.argv[2])))
    else:
        main()
