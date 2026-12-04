"""Alternate installed baseline and candidate wheels, preserving raw timings."""
import argparse
import json
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys

p = argparse.ArgumentParser()
p.add_argument('--baseline', required=True)
p.add_argument('--candidate', required=True)
p.add_argument('--corpus', action='append', required=True)
p.add_argument('--pairs', type=int, default=20)
a = p.parse_args()
worker = Path(__file__).with_name('bench_3d_descriptors_cold.py')
rng = random.Random(20261204)
results = {}
for corpus in a.corpus:
    for operation in ('sasa_per_atom_3d', 'getaway', 'autocorr_3d'):
        rows = []
        for i in range(a.pairs):
            pair = {}
            order = ('baseline', 'candidate') if i % 2 == 0 else ('candidate', 'baseline')
            for name in order:
                env = dict(os.environ, PYTHONPATH=getattr(a, name))
                pair[name] = json.loads(subprocess.check_output([sys.executable, str(worker), corpus, operation], env=env))
            if pair['baseline']['values'] != pair['candidate']['values'] or pair['baseline']['input_sha256'] != pair['candidate']['input_sha256']:
                raise RuntimeError(f'output mismatch: {corpus} {operation} pair {i}')
            rows.append(pair)
        ratios = [x['baseline']['ns'] / x['candidate']['ns'] for x in rows]
        bootstrap = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
        results[f'{Path(corpus).name}/{operation}'] = {'pairs': rows, 'median_ratio': statistics.median(ratios), 'lower_95': bootstrap[249], 'upper_95': bootstrap[9749], 'median_baseline_peak_rss_bytes': statistics.median(x['baseline']['peak_rss_bytes'] for x in rows), 'median_candidate_peak_rss_bytes': statistics.median(x['candidate']['peak_rss_bytes'] for x in rows)}
        print(corpus, operation, statistics.median(ratios), bootstrap[249], file=sys.stderr, flush=True)
print(json.dumps(results, indent=2))
