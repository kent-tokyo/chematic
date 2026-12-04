"""Compare first descriptor calls on fixed small molecules in fresh processes."""
import argparse
import json
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import time

SMILES = ('C', 'CC', 'CCC', 'CCCC', 'CCO', 'CCN', 'C1CC1', 'c1ccccc1', 'CCCCCCCC')


def worker(operation):
    import chematic

    samples = []
    for _ in range(9):
        batch = []
        for smiles in SMILES * 20:
            mol = chematic.from_smiles(smiles)
            coords = [[float(i) * 1.3, float(i % 3), float(i % 2)] for i in range(mol.atom_count)]
            batch.append((mol, coords))
        start = time.perf_counter_ns()
        output = [getattr(mol, operation)(coords) for mol, coords in batch]
        samples.append((time.perf_counter_ns() - start) / len(batch))
    print(json.dumps({'ns': statistics.median(samples), 'values': output}))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--worker')
    parser.add_argument('--baseline')
    parser.add_argument('--candidate')
    parser.add_argument('--pairs', type=int, default=20)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker)
        return
    if not args.baseline or not args.candidate:
        parser.error('--baseline and --candidate are required')
    rng = random.Random(20261204)
    result = {}
    for operation in ('sasa_per_atom_3d', 'getaway', 'autocorr_3d'):
        rows = []
        for index in range(args.pairs):
            pair = {}
            order = ('baseline', 'candidate') if index % 2 == 0 else ('candidate', 'baseline')
            for name in order:
                env = dict(os.environ, PYTHONPATH=getattr(args, name))
                command = [sys.executable, str(Path(__file__)), '--worker', operation]
                pair[name] = json.loads(subprocess.check_output(command, env=env))
            if pair['baseline']['values'] != pair['candidate']['values']:
                raise RuntimeError(f'output mismatch: {operation} pair {index}')
            rows.append(pair)
        ratios = [row['baseline']['ns'] / row['candidate']['ns'] for row in rows]
        bootstrap = sorted(statistics.median(rng.choices(ratios, k=len(ratios))) for _ in range(10000))
        result[operation] = {
            'pairs': rows,
            'median_ratio': statistics.median(ratios),
            'lower_95': bootstrap[249],
            'upper_95': bootstrap[9749],
        }
        print(operation, result[operation]['median_ratio'], result[operation]['lower_95'], file=sys.stderr, flush=True)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
