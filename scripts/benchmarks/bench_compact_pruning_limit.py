#!/usr/bin/env python3
"""Compare two Python wheels on identical compact ensembles, one thread per process.

The corpus is exposed development data. Times omit process startup and exclude
failed calls. Exact hashes cover returned coordinates, energies and indices.
"""
import argparse
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path


def worker(smiles, seed, candidates, limit):
    import chematic
    mol = chematic.from_smiles(smiles).add_hydrogens()
    start = time.perf_counter()
    result = mol.compact_conformer_ensemble(limit, candidates=candidates, random_seed=seed, max_iters=500)
    elapsed = time.perf_counter() - start
    payload = json.dumps(result, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    return {'version': chematic.__version__, 'seconds': elapsed,
            'sha256': hashlib.sha256(payload).hexdigest(), 'embedded': result['embedded'],
            'kept': len(result['conformers']), 'force_field': result['force_field']}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('sdf')
    ap.add_argument('--baseline', required=True, help='Python executable with baseline wheel')
    ap.add_argument('--candidate', required=True, help='Python executable with candidate wheel')
    ap.add_argument('--output', required=True)
    ap.add_argument('--limit', type=int, default=30)
    ap.add_argument('--repeats', type=int, default=3)
    ap.add_argument('--candidates', type=int, default=50)
    ap.add_argument('--return-count', type=int, default=10)
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()
    if min(args.limit, args.repeats, args.candidates, args.return_count) <= 0:
        ap.error('counts must be positive')
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    corpus = Path(args.sdf)
    refs = [m for m in Chem.SDMolSupplier(str(corpus)) if m is not None][:args.limit]
    if len(refs) != args.limit:
        raise ValueError('corpus has fewer readable molecules than requested')
    env = dict(os.environ, RAYON_NUM_THREADS='1')
    rows = []
    for i, ref in enumerate(refs):
        smiles = ref.GetProp('smiles')
        row = {'name': ref.GetProp('_Name'), 'smiles': smiles, 'runs': []}
        for repeat in range(args.repeats):
            arms = [('baseline', args.baseline), ('candidate', args.candidate)]
            if (i + repeat) % 2:
                arms.reverse()
            pair = {}
            for name, interpreter in arms:
                try:
                    result = subprocess.run([interpreter, '-s', __file__, '--worker', smiles,
                                             str(args.seed), str(args.candidates), str(args.return_count)],
                                            env=env, capture_output=True, text=True, timeout=300)
                except subprocess.TimeoutExpired:
                    pair[name] = {'error': 'timeout', 'timeout_seconds': 300}
                    continue
                if result.returncode:
                    pair[name] = {'error': result.stderr[-1000:], 'returncode': result.returncode}
                else:
                    pair[name] = json.loads(result.stdout)
            row['runs'].append(pair)
        rows.append(row)
        print(f'{i + 1}/{len(refs)} {row["name"]}', file=sys.stderr, flush=True)
    valid = [pair for row in rows for pair in row['runs']
             if all('sha256' in pair[x] for x in ('baseline', 'candidate'))]
    times = {arm: [pair[arm]['seconds'] for pair in valid] for arm in ('baseline', 'candidate')}
    report = {'corpus_sha256': hashlib.sha256(corpus.read_bytes()).hexdigest(),
              'host': platform.platform(), 'machine': platform.machine(),
              'seed': args.seed, 'candidates': args.candidates, 'return_count': args.return_count,
              'repeats': args.repeats, 'requested_molecules': args.limit,
              'successful_pairs': len(valid),
              'exact_pairs': sum(p['baseline']['sha256'] == p['candidate']['sha256'] for p in valid),
              'median_seconds': {k: statistics.median(v) if v else None for k, v in times.items()},
              'rows': rows}
    Path(args.output).write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'rows'}, indent=2))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        print(json.dumps(worker(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))))
    else:
        main()
