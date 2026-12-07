#!/usr/bin/env python3
"""Verify stored old/new compact ensembles and summarize their timings."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import statistics


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('fixture', type=Path)
parser.add_argument('results', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
fixture = json.loads(gzip.decompress(args.fixture.read_bytes()))
data = json.loads(gzip.decompress(args.results.read_bytes()))
if data['fixture_sha256'] != sha(args.fixture):
    parser.error('fixture hash mismatch')
if data['script_sha256'] != sha('scripts/validation/compact_prune_end_to_end.py'):
    parser.error('probe hash mismatch')
rows = data['rows']
if len(rows) != 16 or [r['name'] for r in rows] != [r['name'] for r in fixture['rows']]:
    parser.error('unexpected rows')
base_hashes, candidate_hashes = set(), set()
old, new = [], []
for row in rows:
    if 'error' in row or not row['all_outputs_exact']:
        parser.error(f"failed row {row['name']}")
    base_hashes.add(row['baseline_extension_sha256'])
    candidate_hashes.add(row['candidate_extension_sha256'])
    results = row['baseline_results'] + row['candidate_results']
    if len(row['baseline_results']) != 2 or len(row['candidate_results']) != 2:
        parser.error('unexpected result count')
    encoded = [json.dumps(x, sort_keys=True, separators=(',', ':')) for x in results]
    if any(x != encoded[0] for x in encoded):
        parser.error(f"ensemble differs for {row['name']}")
    result = results[0]
    digest = hashlib.sha256(encoded[0].encode()).hexdigest()
    if row['result_sha256'] != digest or row['primary_count'] != result['primary_count']:
        parser.error(f"result digest or prefix mismatch for {row['name']}")
    if row['candidate_indices'] != [c['candidate_index'] for c in result['conformers']]:
        parser.error(f"candidate indices differ for {row['name']}")
    if any(len(row[k]) != 2 or any(n <= 0 for n in row[k]) for k in ('baseline_ns', 'candidate_ns')):
        parser.error(f"bad timings for {row['name']}")
    old.append(statistics.median(row['baseline_ns']))
    new.append(statistics.median(row['candidate_ns']))
if len(base_hashes) != 1 or len(candidate_hashes) != 1:
    parser.error('inconsistent extension hashes')
summary = {'fixture_sha256': sha(args.fixture), 'results_sha256': sha(args.results),
           'verifier_sha256': sha(__file__), 'count': len(rows), 'exact': len(rows),
           'baseline_extension_sha256': next(iter(base_hashes)),
           'candidate_extension_sha256': next(iter(candidate_hashes)),
           'median_case_baseline_ns': statistics.median(old),
           'median_case_candidate_ns': statistics.median(new),
           'median_case_speedup': statistics.median(a / b for a, b in zip(old, new))}
args.output.write_text(json.dumps(summary, indent=2, sort_keys=True) + '\n')
print(json.dumps(summary, sort_keys=True))
