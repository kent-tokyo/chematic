#!/usr/bin/env python3
"""Audit recorded fill selections against the original ten PDB shards."""
import collections
import glob
import gzip
import hashlib
import json
import sys
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)) as stream:
        return json.load(stream)


source_dir, probe_path = Path(sys.argv[1]), Path(sys.argv[2])
files = sorted(glob.glob(str(source_dir / 'seed42-shard*.json*')))
probe_open = gzip.open if probe_path.suffix == '.gz' else open
with probe_open(probe_path, 'rt') as stream:
    data = [json.loads(line) for line in stream]
meta, rows = data[0], data[1:]
actual_hashes = {}
for path in files:
    name = Path(path).name
    if name in meta['original_shards']:
        actual_hashes[name] = sha(path)
    elif name.endswith('.gz') and name[:-3] in meta['original_shards']:
        with gzip.open(path, 'rb') as stream:
            actual_hashes[name[:-3]] = hashlib.sha256(stream.read()).hexdigest()
    else:
        raise ValueError('unexpected original shard')
if actual_hashes != meta['original_shards']:
    raise ValueError('original shard digests differ')
original = [row for path in files for row in read(path)['rows']]
by_name = {r['name']: r for r in original}
if len(original) != 300 or len(by_name) != 300 or len(rows) != 300 or {r['name'] for r in rows} != set(by_name):
    raise ValueError('original or probe rows missing or duplicated')
counts = collections.Counter(r['outcome'] for r in rows)
gains, issues = [], []
for row in rows:
    source = by_name[row['name']]['arms']['chematic-compact10']
    if row['outcome'] != 'ok':
        issues.append({'name': row['name'], 'outcome': row['outcome'], 'error': row.get('error')})
        continue
    primary, filled, scores = row['primary_indices'], row['fill_indices'], row['scores']
    if filled[:len(primary)] != primary or len(filled) > 10 or len(set(filled)) != len(filled):
        raise ValueError(f"invalid primary prefix or output count: {row['name']}")
    if len(primary) != source['n'] or len(row['candidate_indices']) != row['candidate_count']:
        raise ValueError(f"invalid original or candidate count: {row['name']}")
    actual = [scores[str(i)] for i in primary]
    if any(abs(a - b) > 1e-6 for a, b in zip(actual, source['rms_optimized'])):
        raise ValueError(f"original selected RMS sequence differs: {row['name']}")
    baseline, after = min(actual), min(scores[str(i)] for i in filled)
    if abs(row['primary_best'] - baseline) > 1e-10 or abs(row['fill_best'] - after) > 1e-10 or after > baseline + 1e-10:
        raise ValueError(f"best-score mismatch: {row['name']}")
    counts['primary_within_1a'] += baseline <= 1
    counts['fill_within_1a'] += after <= 1
    counts['additional_conformers'] += len(filled) - len(primary)
    counts['inputs_with_additions'] += len(filled) > len(primary)
    if baseline > 1 and after <= 1:
        gains.append(row['name'])
print(json.dumps({'counts': dict(sorted(counts.items())), 'gains': gains, 'issues': issues}, indent=2, sort_keys=True))
