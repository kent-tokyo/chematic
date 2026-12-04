#!/usr/bin/env python3
"""Alternate release builds and check bit-exact graph matrix outputs."""
import argparse
import json
import os
import random
import statistics
import subprocess
import sys
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument('baseline')
p.add_argument('candidate')
p.add_argument('--blocks', type=int, default=20)
p.add_argument('--cold', action='store_true')
p.add_argument('--output', required=True)
a = p.parse_args()
worker = Path(__file__).with_name('bench_graph_matrices.py')
cases = ['chain8', 'chain128', 'chain256', 'chain512', 'chain1024', 'chembl', 'nci']
operations = ['adjacency', 'distance', 'weighted']
rng = random.Random(8492)
results = {}
for case in cases:
    for operation in operations:
        pairs = []
        for block in range(a.blocks):
            result = {}
            for label in (('baseline', 'candidate') if block % 2 == 0 else ('candidate', 'baseline')):
                env = dict(os.environ, PYTHONPATH=getattr(a, label))
                command = [sys.executable, str(worker), '--case', case, '--operation', operation]
                if a.cold:
                    command.append('--cold')
                raw = subprocess.check_output(command, env=env)
                result[label] = json.loads(raw)
            if result['baseline']['digest'] != result['candidate']['digest'] or result['baseline']['sizes'] != result['candidate']['sizes']:
                raise RuntimeError(f'output differs: {case} {operation}')
            pairs.append(result)
        ratios = [pair['baseline']['ns'] / pair['candidate']['ns'] for pair in pairs]
        boot = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
        results[f'{case}/{operation}'] = {'speedup': statistics.median(ratios), 'bootstrap_95': [boot[250], boot[9749]], 'pairs': pairs}
        print(case, operation, results[f'{case}/{operation}']['speedup'], flush=True, file=sys.stderr)
        Path(a.output).write_text(json.dumps(results, indent=2) + '\n')
