"""Compare two installed builds with alternating fresh-process, cold-call batches."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys

parser = argparse.ArgumentParser()
parser.add_argument('--baseline', required=True)
parser.add_argument('--candidate', required=True)
parser.add_argument('--pairs', type=int, default=20)
args = parser.parse_args()
worker = Path(__file__).with_name('bench_topology_indices.py')
rng = random.Random(20261203)
result = {}
for corpus in ('chembl', 'nci', 'chain8'):
    for operation in ('autocorr_2d', 'padmakar_ivan_index', 'wiener_index'):
        rows = []
        expected = None
        for i in range(args.pairs):
            values = {}
            order = ('baseline', 'candidate') if i % 2 == 0 else ('candidate', 'baseline')
            for label in order:
                env = dict(os.environ, PYTHONPATH=getattr(args, label))
                sample = json.loads(subprocess.check_output([sys.executable, str(worker), corpus, operation], env=env))
                digest = hashlib.sha256(json.dumps(sample['values'], sort_keys=True, allow_nan=False).encode()).hexdigest()
                if expected is None:
                    expected = digest
                if expected != digest:
                    raise RuntimeError(f'output mismatch for {corpus} {operation} {label} pair {i}')
                values[label] = sample['ns']
            rows.append(values)
        ratios = [r['baseline'] / r['candidate'] for r in rows]
        estimates = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
        result[f'{corpus}/{operation}'] = {'pairs': rows, 'sha256': expected, 'median_ratio': statistics.median(ratios), 'bootstrap_95_low': estimates[249], 'bootstrap_95_high': estimates[9749]}
        print(f'{corpus} {operation}: {statistics.median(ratios):.3f}x, lower 95% {estimates[249]:.3f}x', file=sys.stderr, flush=True)
print(json.dumps(result, indent=2))
