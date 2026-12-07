#!/usr/bin/env python3
"""Compare one-thread SMARTS batch APIs across fresh processes."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def worker(corpus, patterns):
    import chematic
    rows = []
    with corpus.open() as f:
        for line in f:
            rows.append(line.strip())
            if len(rows) == 1000:
                break
    if len(rows) != 1000 or not all(rows):
        raise ValueError('expected 1,000 nonempty rows')
    queries = json.loads(patterns.read_text())
    if len(queries) != 100:
        raise ValueError('expected 100 SMARTS')
    q = chematic.SmartsSet(queries)
    mols = [chematic.from_smiles(s) for s in rows]
    result = {}
    for size in (1, 10, 100, 1000):
        for mode in ('smiles', 'molecules'):
            data = rows if mode == 'smiles' else mols
            batches = [data[i:i + size] for i in range(0, len(data), size)]
            start = time.perf_counter_ns()
            outputs = []
            for batch in batches:
                if mode == 'smiles':
                    outputs.extend(q.get_matches_smiles(batch, n_threads=1))
                else:
                    outputs.extend(q.get_matches_many(batch, n_threads=1))
            elapsed = time.perf_counter_ns() - start
            digest = hashlib.sha256(json.dumps(outputs, separators=(',', ':')).encode()).hexdigest()
            result[f'{mode}-{size}'] = {'ns': elapsed, 'sha256': digest}
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--patterns', type=Path, required=True)
    p.add_argument('--baseline', type=Path)
    p.add_argument('--candidate', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--pairs', type=int, default=20)
    p.add_argument('--worker', action='store_true')
    a = p.parse_args()
    if a.worker:
        print(json.dumps(worker(a.corpus, a.patterns)))
        return
    if not a.baseline or not a.candidate or not a.output or a.pairs < 1:
        p.error('baseline, candidate, output and positive pairs are required')
    paths, pairs = (a.baseline, a.candidate), []
    for i in range(a.pairs):
        row = {}
        for j in (i % 2, 1 - i % 2):
            env = os.environ.copy()
            env['PYTHONPATH'] = str(paths[j])
            raw = subprocess.check_output([sys.executable, __file__, '--worker', '--corpus', str(a.corpus),
                                           '--patterns', str(a.patterns)], env=env, text=True)
            row[j] = json.loads(raw)
        for key in row[0]:
            if row[0][key]['sha256'] != row[1][key]['sha256']:
                raise ValueError(f'output differs for {key}')
        pairs.append([row[0], row[1]])
        print(f'pair {i + 1}/{a.pairs}', flush=True)
    with a.corpus.open('rb') as f:
        corpus_sha = hashlib.file_digest(f, 'sha256').hexdigest()
    a.output.write_text(json.dumps({'corpus_sha256': corpus_sha, 'pairs': pairs}, indent=2) + '\n')


if __name__ == '__main__':
    main()
