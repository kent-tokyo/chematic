"""Measure fixture records using alternating first-call or warmed processes."""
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
parser.add_argument('--warm', action='store_true', help='call each API once before timing')
parser.add_argument('--operation', choices=('estate_indices', 'estate_vsa', 'usrcat'),
                    help='measure only one API')
args = parser.parse_args()
worker = Path(__file__).with_name('bench_estate_usrcat_full.py')
fixtures = worker.parents[1] / 'fixtures'
rng = random.Random(20261204)
result = {'inputs': {name: hashlib.sha256((fixtures / file).read_bytes()).hexdigest()
                    for name, file in [('chembl', 'chembl_accuracy_corpus_4999.smi'),
                                       ('nci', 'nci_first_5k_smiles_only.smi')]},
          'warm': args.warm, 'measurements': {}}
for corpus in ('chembl', 'nci'):
    for operation in ((args.operation,) if args.operation else ('estate_indices', 'estate_vsa', 'usrcat')):
        pairs = []
        expected = None
        for i in range(args.pairs):
            row = {}
            for label in (('baseline', 'candidate') if i % 2 == 0 else ('candidate', 'baseline')):
                env = dict(os.environ, PYTHONPATH=getattr(args, label), RAYON_NUM_THREADS='1',
                           CHEMATIC_BENCH_WARM='1' if args.warm else '0')
                sample = json.loads(subprocess.check_output(
                    [sys.executable, str(worker), corpus, operation], env=env))
                identity = (sample['sha256'], sample['count'], sample['parse_errors'])
                if expected is None:
                    expected = identity
                if identity != expected:
                    raise RuntimeError(f'different output: {corpus}/{operation} {label} pair {i}')
                row[label] = sample['ns']
                row[label + '_peak_rss'] = sample['peak_rss_native_units']
            pairs.append(row)
        ratios = [pair['baseline'] / pair['candidate'] for pair in pairs]
        boot = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
        measurement = {'pairs': pairs, 'output_sha256': expected[0], 'parsed': expected[1],
                       'parse_errors': expected[2], 'median_ratio': statistics.median(ratios),
                       'bootstrap_95_low': boot[249], 'bootstrap_95_high': boot[9749]}
        result['measurements'][f'{corpus}/{operation}'] = measurement
        print(f"{corpus} {operation}: {measurement['median_ratio']:.3f}x, "
              f"lower 95% {measurement['bootstrap_95_low']:.3f}x", file=sys.stderr, flush=True)
print(json.dumps(result, indent=2))
