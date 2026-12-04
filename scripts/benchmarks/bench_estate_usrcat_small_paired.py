"""Compare one first descriptor call on individual small-molecule inputs."""
import argparse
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
parser.add_argument('--operation', choices=('estate_indices', 'estate_vsa', 'usrcat'), required=True)
parser.add_argument('--pairs', type=int, default=10)
parser.add_argument('--smiles', help='measure only this input')
args = parser.parse_args()
inputs = ['C', 'CC', 'CCO', 'C1CCCCC1', 'c1ccccc1', 'N', 'COC', 'CC(=O)O',
          'C1=CC=CC=C1', 'C.C', 'CC(C)O', 'C#N', 'N1CC2CCC1C2',
          'C1C2CC3CC1CC(C2)C3', 'c1ccc2ccccc2c1', '[H]C1=CC2=CC=CC=C2C=C1']
if args.smiles is not None:
    inputs = [args.smiles]
worker = Path(__file__).with_name('bench_estate_usrcat_small_one.py')
rng = random.Random(20261204)
result = {}
for smiles in inputs:
    pairs = []
    expected = None
    for i in range(args.pairs):
        row = {}
        for label in (('baseline', 'candidate') if i % 2 == 0 else ('candidate', 'baseline')):
            env = dict(os.environ, PYTHONPATH=getattr(args, label), RAYON_NUM_THREADS='1')
            sample = json.loads(subprocess.check_output(
                [sys.executable, str(worker), smiles, args.operation], env=env))
            if expected is None:
                expected = sample['sha256']
            if sample['sha256'] != expected:
                raise RuntimeError(f'different output for {smiles} in pair {i}')
            row[label] = sample['ns']
        pairs.append(row)
    ratios = [row['baseline'] / row['candidate'] for row in pairs]
    boot = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
    result[smiles] = {'pairs': pairs, 'median_speedup': statistics.median(ratios),
                      'bootstrap_95_low': boot[249], 'sha256': expected}
print(json.dumps(result, indent=2))
