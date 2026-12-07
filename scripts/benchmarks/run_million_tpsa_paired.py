#!/usr/bin/env python3
"""Run million-row TPSA workers in rotating order and retain each observation."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--chematic-path', type=Path, required=True)
    p.add_argument('--cosmolkit-path', type=Path, required=True)
    p.add_argument('--rdkit-path', type=Path)
    p.add_argument('--blocks', type=int, default=5)
    p.add_argument('--limit', type=int, default=1_000_000)
    a = p.parse_args()
    if a.blocks < 1 or a.limit < 1:
        p.error('blocks and limit must be positive')
    a.output_dir.mkdir(parents=True, exist_ok=True)
    script = Path(__file__).with_name('bench_million_tpsa.py')
    arms = [('chematic', a.chematic_path), ('rdkit', a.rdkit_path), ('cosmolkit', a.cosmolkit_path)]
    expected, blocks = {}, []
    for i in range(a.blocks):
        order = arms[i % len(arms):] + arms[:i % len(arms)]
        row = {}
        for name, path in order:
            env = os.environ.copy()
            env.pop('PYTHONPATH', None)
            if path is not None:
                env['PYTHONPATH'] = str(path)
            out = a.output_dir / f'{name}.tsv'
            proc = subprocess.run([sys.executable, str(script), '--engine', name,
                                   '--corpus', str(a.corpus), '--output', str(out),
                                   '--limit', str(a.limit)], env=env, check=True,
                                  capture_output=True, text=True)
            record = json.loads(proc.stdout)
            if name in expected and record['output_sha256'] != expected[name]:
                raise ValueError(f'{name} output changed between blocks')
            expected[name] = record['output_sha256']
            row[name] = record
            print(f'block {i + 1} {name} {record["timed_ns"] / 1e9:.3f}s', flush=True)
        blocks.append({'order': [name for name, _ in order], 'arms': row})
        (a.output_dir / 'paired.json').write_text(json.dumps({'blocks': blocks}, indent=2) + '\n')


if __name__ == '__main__':
    main()
