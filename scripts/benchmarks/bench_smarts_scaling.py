#!/usr/bin/env python3
"""Measure one-thread and multithreaded SMARTS batch processing."""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time


def worker(a):
    import chematic
    from importlib.metadata import version
    patterns = json.loads(a.patterns.read_text())
    if len(patterns) != 100:
        raise ValueError('expected exactly 100 patterns')
    q = chematic.SmartsSet(patterns)
    h = hashlib.sha256()
    elapsed = rows = failures = 0
    with a.corpus.open() as f:
        while rows < a.limit:
            batch = [s.strip() for s in itertools.islice(f, min(a.batch, a.limit - rows))]
            if not batch:
                break
            t = time.perf_counter_ns()
            output = q.get_matches_smiles(batch, n_threads=a.worker)
            elapsed += time.perf_counter_ns() - t
            if len(output) != len(batch):
                raise ValueError('output count differs from batch length')
            for matches in output:
                rows += 1
                if matches is None:
                    failures += 1
                    h.update(b'ERROR\n')
                    continue
                if matches != sorted(set(matches)) or any(i < 0 or i >= 100 for i in matches):
                    raise ValueError(f'invalid match indices at row {rows}')
                h.update(f'{sum(1 << i for i in matches):025x}\n'.encode())
    if rows != a.limit:
        raise ValueError(f'expected {a.limit} rows, received {rows}')
    return {'threads': a.worker, 'version': version('chematic'), 'rows': rows, 'failures': failures,
            'timed_ns': elapsed, 'output_sha256': h.hexdigest(),
            'rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'platform': platform.platform(), 'python': platform.python_version()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--patterns', type=Path, required=True)
    p.add_argument('--site', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--batch', type=int, default=10000)
    p.add_argument('--limit', type=int, default=1000000)
    p.add_argument('--blocks', type=int, default=5)
    p.add_argument('--worker', type=int)
    a = p.parse_args()
    if a.batch < 1 or a.limit < 1 or a.blocks < 1 or (a.worker is not None and a.worker < 1):
        p.error('batch, limit, blocks and worker threads must be positive')
    if a.worker is not None:
        print(json.dumps(worker(a)))
        return
    if not a.site or not a.output:
        p.error('site and output are required')
    arms = [1, 2, 4, 8, 16, 32]
    blocks, expected = [], None
    for i in range(a.blocks):
        order = arms[i % len(arms):] + arms[:i % len(arms)]
        row = {}
        for n in order:
            env = os.environ.copy()
            env['PYTHONPATH'] = str(a.site)
            raw = subprocess.check_output([sys.executable, __file__, '--worker', str(n),
                                           '--corpus', str(a.corpus), '--patterns', str(a.patterns),
                                           '--limit', str(a.limit), '--batch', str(a.batch)],
                                          env=env, text=True)
            value = json.loads(raw)
            if expected is not None and value['output_sha256'] != expected:
                raise ValueError(f'output differs for {n} threads')
            expected = value['output_sha256']
            row[str(n)] = value
            print(f'block {i + 1} threads {n}: {value["timed_ns"] / 1e9:.3f}s', flush=True)
        blocks.append({'order': order, 'arms': row})
        a.output.write_text(json.dumps({'blocks': blocks}, indent=2) + '\n')


if __name__ == '__main__':
    main()
