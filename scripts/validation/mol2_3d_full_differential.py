#!/usr/bin/env python3
"""Compare checked 3D MOL2 output against RDKit on a bounded corpus.

Rows run in isolated sequential subprocesses. A `different` result is a
reader discrepancy, not necessarily a chemical error. The default corpus
hash pins the original exposed set; another hash must be specified explicitly.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import importlib.metadata
import json
import math
import os
import platform
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

DEFAULT_CORPUS_SHA256 = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'
WORKER_RESULTS = {'exact', 'different', 'identity_mismatch', 'readback_rejected',
                  'embedding_or_input_rejected', 'rdkit_input_parse_failed', 'rdkit_output_parse_failed'}
MAX_MESSAGE = 4000


def worker(index, smiles, seed, max_seeds):
    import chematic
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    before = Chem.MolFromSmiles(smiles)
    if before is None:
        return {'i': index, 'result': 'rdkit_input_parse_failed'}
    try:
        text = chematic.smiles_to_mol2_3d_checked(smiles, random_seed=seed, max_seeds=max_seeds)
    except ValueError as exc:
        error = str(exc)
        # These are library-error classifications, not an independent diagnosis.
        kind = ('identity_mismatch' if 'identity differs' in error else
                'readback_rejected' if 'read-back' in error else 'embedding_or_input_rejected')
        return {'i': index, 'result': kind, 'error': error[:MAX_MESSAGE]}
    after = Chem.MolFromMol2Block(text)
    if after is None:
        return {'i': index, 'result': 'rdkit_output_parse_failed'}
    expected = Chem.MolToSmiles(before, canonical=True, isomericSmiles=True)
    actual = Chem.MolToSmiles(after, canonical=True, isomericSmiles=True)
    return {'i': index, 'result': 'exact' if expected == actual else 'different',
            'expected': expected, 'actual': actual}


def paths_alias(first: Path, second: Path) -> bool:
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def corpus_rows(source: bytes, count: int):
    """Retain each selected SMILES token and its one-based physical line."""
    rows = []
    for line_no, line in enumerate(source.decode('utf-8').splitlines(), 1):
        fields = line.split()
        if fields:
            rows.append((line_no, fields[0]))
            if len(rows) == count:
                break
    if len(rows) != count:
        raise ValueError('corpus is shorter than requested')
    return rows


def validate_worker_row(value, index):
    if not isinstance(value, dict) or type(value.get('i')) is not int or value['i'] != index:
        raise ValueError('worker index or result object is invalid')
    result = value.get('result')
    if not isinstance(result, str) or result not in WORKER_RESULTS:
        raise ValueError('worker result is unknown')
    allowed = {'i', 'result', 'expected', 'actual'} if result in ('exact', 'different') else {'i', 'result', 'error'}
    if not set(value) <= allowed:
        raise ValueError('worker result contains unexpected fields')
    if 'error' in value and (not isinstance(value['error'], str) or len(value['error']) > MAX_MESSAGE):
        raise ValueError('worker error is invalid')
    if result in ('exact', 'different'):
        expected, actual = value.get('expected'), value.get('actual')
        if not isinstance(expected, str) or not expected or not isinstance(actual, str) or not actual:
            raise ValueError('worker identity fields are invalid')
        if (expected == actual) != (result == 'exact'):
            raise ValueError('worker identity result is inconsistent')
    return value


def run_one(index, smiles, seed, max_seeds, timeout):
    start = time.monotonic_ns()
    try:
        proc = subprocess.run([sys.executable, '-s', str(Path(__file__).resolve()), '--worker',
                               str(index), smiles, str(seed), str(max_seeds)],
                              text=True, capture_output=True, timeout=timeout, encoding='utf-8', errors='replace')
    except subprocess.TimeoutExpired:
        row = {'i': index, 'result': 'timeout'}
    except OSError as exc:
        row = {'i': index, 'result': 'worker_start_failed', 'error': str(exc)[:MAX_MESSAGE]}
    else:
        if proc.returncode:
            row = {'i': index, 'result': 'worker_error', 'returncode': proc.returncode,
                   'error': proc.stderr[-MAX_MESSAGE:]}
        else:
            try:
                if len(proc.stdout) > 1_000_000:
                    raise ValueError('worker output exceeds protocol limit')
                row = validate_worker_row(json.loads(proc.stdout), index)
            except (TypeError, ValueError) as exc:
                row = {'i': index, 'result': 'worker_protocol_error', 'error': str(exc)[:MAX_MESSAGE]}
    row['elapsed_ns'] = time.monotonic_ns() - start
    return row


def write_report(path: Path, report, *, overwrite: bool):
    """Publish a complete JSON file without overwriting unless requested."""
    payload = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + '\n'
    temp_name = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='\n',
                                         dir=path.parent, prefix='.mol2-evidence-', delete=False) as out:
            temp_name = out.name
            out.write(payload)
        if overwrite:
            os.replace(temp_name, path)
            temp_name = None
        else:
            os.link(temp_name, path)  # atomic create, refuses an existing destination
    finally:
        if temp_name is not None:
            os.unlink(temp_name)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('corpus', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--count', type=int, default=400)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--max-seeds', type=int, default=2)
    ap.add_argument('--timeout', type=float, default=60)
    ap.add_argument('--corpus-sha256', default=DEFAULT_CORPUS_SHA256)
    ap.add_argument('--overwrite', action='store_true')
    args = ap.parse_args()
    if args.count <= 0 or not math.isfinite(args.timeout) or args.timeout <= 0:
        ap.error('count and finite timeout must be positive')
    if not 1 <= args.max_seeds <= 16 or not 0 <= args.seed <= 2**31 - 1:
        ap.error('seed must fit nonnegative i32 and max-seeds must be 1..16')
    if args.seed * args.max_seeds > 2**31 - 1:
        ap.error('seed schedule exceeds i32 range')
    if not re.fullmatch(r'[0-9a-f]{64}', args.corpus_sha256):
        ap.error('corpus-sha256 must be 64 lowercase hexadecimal digits')
    if paths_alias(args.corpus, args.output) or paths_alias(Path(__file__), args.output):
        ap.error('output must not alias corpus or benchmark script')
    if args.output.exists() and not args.overwrite:
        ap.error('output already exists; use --overwrite explicitly')
    if not args.output.parent.is_dir():
        ap.error('output directory does not exist')
    source = args.corpus.read_bytes()
    digest = hashlib.sha256(source).hexdigest()
    if digest != args.corpus_sha256:
        raise ValueError('unexpected corpus hash')
    smiles = corpus_rows(source, args.count)
    rows, counts = [], Counter()
    for i, (line_no, text) in enumerate(smiles):
        row = run_one(i, text, args.seed, args.max_seeds, args.timeout)
        row['source_line'] = line_no
        counts[row['result']] += 1
        rows.append(row)
        if (i + 1) % 20 == 0:
            print(f'{i + 1}/{len(smiles)} {dict(counts)}', file=sys.stderr, flush=True)
    report = {'schema': 'mol2-3d-differential/2', 'corpus_sha256': digest, 'requested': args.count,
              'seed': args.seed, 'max_seeds': args.max_seeds, 'timeout_seconds': args.timeout,
              'python': sys.version, 'platform': platform.platform(), 'machine': platform.machine(),
              'chematic': importlib.metadata.version('chematic'), 'rdkit': importlib.metadata.version('rdkit'),
              'counts': dict(counts), 'rows': rows}
    write_report(args.output, report, overwrite=args.overwrite)
    print(json.dumps(report['counts'], indent=2))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        print(json.dumps(worker(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])), allow_nan=False))
    else:
        main()
