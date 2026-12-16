#!/usr/bin/env python3
"""Run million-row TPSA workers in rotating order and retain each observation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

if __package__:
    from .path_utilities import paths_alias
else:
    from path_utilities import paths_alias


def validate_output_paths(corpus, output_dir):
    outputs = [output_dir / 'paired.json']
    for name in ('chematic', 'rdkit', 'cosmolkit'):
        output = output_dir / f'{name}.tsv'
        outputs.extend((output, output.with_suffix(output.suffix + '.json')))
    paths = [corpus, *outputs]
    for i, first in enumerate(paths):
        for second in paths[i + 1:]:
            if paths_alias(first, second):
                raise ValueError(f'corpus and output paths must be distinct: {first}, {second}')


def check_corpus_identity(record, expected):
    """Reject paired measurements made from different inputs."""
    digest, rows = record.get('input_sha256'), record.get('rows')
    if (not isinstance(digest, str) or len(digest) != 64
            or any(c not in '0123456789abcdef' for c in digest)
            or type(rows) is not int or rows <= 0):
        raise ValueError('invalid input evidence in worker report')
    current = (digest, rows)
    if expected is not None and current != expected:
        raise ValueError('workers did not read the same corpus rows')
    return current


def validate_worker_output(record, output, expected_engine):
    if record.get('engine') != expected_engine:
        raise ValueError('worker returned a different engine')
    elapsed = record.get('timed_ns')
    if type(elapsed) is not int or elapsed < 0:
        raise ValueError('invalid worker timing')
    digest = hashlib.sha256()
    count = 0
    with output.open('rb') as source:
        for line in source:
            digest.update(line)
            count += 1
    if digest.hexdigest() != record.get('output_sha256') or count != record['rows']:
        raise ValueError('worker output does not match its report')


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
    try:
        validate_output_paths(a.corpus, a.output_dir)
    except ValueError as error:
        p.error(str(error))
    a.output_dir.mkdir(parents=True, exist_ok=True)
    script = Path(__file__).with_name('bench_million_tpsa.py')
    arms = [('chematic', a.chematic_path), ('rdkit', a.rdkit_path), ('cosmolkit', a.cosmolkit_path)]
    expected, blocks = {}, []
    expected_corpus = None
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
            expected_corpus = check_corpus_identity(record, expected_corpus)
            validate_worker_output(record, out, name)
            if name in expected and record['output_sha256'] != expected[name]:
                raise ValueError(f'{name} output changed between blocks')
            expected[name] = record['output_sha256']
            row[name] = record
            print(f'block {i + 1} {name} {record["timed_ns"] / 1e9:.3f}s', flush=True)
        blocks.append({'order': [name for name, _ in order], 'arms': row})
        (a.output_dir / 'paired.json').write_text(json.dumps({'blocks': blocks}, indent=2) + '\n')


if __name__ == '__main__':
    main()
