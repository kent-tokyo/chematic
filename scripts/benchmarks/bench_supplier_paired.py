#!/usr/bin/env python3
"""Compare supplier indexing with alternating fresh processes and bootstrap CIs."""
import argparse
import json
import os
import random
import statistics
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument('baseline')
p.add_argument('candidate')
p.add_argument('--blocks', type=int, default=20)
p.add_argument('--output', required=True)
args = p.parse_args()
rng = random.Random(928374)
result = {}
for size in (512, 4096):
    ratios = {}
    observations = []
    for block in range(args.blocks):
        pair = {}
        for label in (('baseline', 'candidate') if block % 2 == 0 else ('candidate', 'baseline')):
            env = dict(os.environ, PYTHONPATH=getattr(args, label))
            raw = subprocess.check_output([sys.executable, str(HERE / 'bench_supplier_random_access.py'), '--size', str(size), '--repeats', '3'], env=env)
            pair[label] = json.loads(raw)
        for key in pair['baseline']:
            a, b = pair['baseline'][key], pair['candidate'][key]
            if a['outputs'] != b['outputs']:
                raise RuntimeError(f'output mismatch: {size} {key}')
            ratios.setdefault(key, []).append(a['median_ns'] / b['median_ns'])
        observations.append({label: {key: value['median_ns'] for key, value in pair[label].items()} for label in pair})
    summary = {}
    for key, values in ratios.items():
        boot = sorted(statistics.median(rng.choices(values, k=len(values))) for _ in range(10000))
        summary[key] = {'median_speedup': statistics.median(values), 'bootstrap_95': [boot[250], boot[9749]]}
    result[str(size)] = {'summary': summary, 'observations_ns': observations}
    print(size, summary, file=sys.stderr, flush=True)
Path(args.output).write_text(json.dumps(result, indent=2) + '\n')
