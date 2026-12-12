#!/usr/bin/env python3
"""Run 100-SMARTS workers in rotating order, preserving each observation."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def check_input_identity(record, expected):
    """Require every paired worker to use the same corpus and SMARTS."""
    hashes = (record.get('input_sha256'), record.get('patterns_sha256'))
    rows = record.get('rows')
    if (any(not isinstance(digest, str) or len(digest) != 64
            or any(c not in '0123456789abcdef' for c in digest) for digest in hashes)
            or type(rows) is not int or rows <= 0):
        raise ValueError('invalid input evidence in worker report')
    current = (*hashes, rows)
    if expected is not None and current != expected:
        raise ValueError('workers did not read the same corpus and SMARTS patterns')
    return current


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--patterns', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--chematic-path', type=Path, required=True)
    p.add_argument('--cosmolkit-path', type=Path, required=True)
    p.add_argument('--rdkit-path', type=Path, required=True)
    p.add_argument('--blocks', type=int, default=3)
    p.add_argument('--start-order', type=int, default=0,
                   help='rotation offset when continuing a separately captured block')
    p.add_argument('--limit', type=int, default=1_000_000)
    a = p.parse_args()
    if a.blocks < 1 or a.limit < 1 or a.start_order < 0:
        p.error('blocks and limit must be positive and start-order nonnegative')
    a.output_dir.mkdir(parents=True, exist_ok=True)
    script = Path(__file__).with_name('bench_million_smarts.py')
    arms = [('chematic', a.chematic_path), ('rdkit', a.rdkit_path), ('cosmolkit', a.cosmolkit_path)]
    expected, blocks = {}, []
    expected_input = None
    for i in range(a.blocks):
        offset = (i + a.start_order) % len(arms)
        order = arms[offset:] + arms[:offset]
        row = {}
        for name, path in order:
            env = os.environ.copy()
            env['PYTHONPATH'] = str(path)
            out = a.output_dir / f'{name}.tsv'
            proc = subprocess.run([sys.executable, str(script), '--engine', name,
                                   '--corpus', str(a.corpus), '--patterns', str(a.patterns),
                                   '--output', str(out), '--limit', str(a.limit)],
                                  env=env, check=True, capture_output=True, text=True)
            record = json.loads(proc.stdout)
            expected_input = check_input_identity(record, expected_input)
            if name in expected and record['output_sha256'] != expected[name]:
                raise ValueError(f'{name} output changed between blocks')
            expected[name] = record['output_sha256']
            row[name] = record
            print(f'block {i + 1} {name} {record["timed_ns"] / 1e9:.3f}s', flush=True)
        blocks.append({'order': [name for name, _ in order], 'arms': row})
        (a.output_dir / 'paired.json').write_text(json.dumps({'blocks': blocks}, indent=2) + '\n')


if __name__ == '__main__':
    main()
