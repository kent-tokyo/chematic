#!/usr/bin/env python3
"""Summarize the manual release-mode fixed-candidate pruning comparison."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform
import statistics
import subprocess


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def group(rows):
    old = [statistics.median(r['legacy_ns']) for r in rows]
    new = [statistics.median(r['reused_ns']) for r in rows]
    return {'count': len(rows), 'median_case_legacy_ns': statistics.median(old),
            'median_case_reused_ns': statistics.median(new),
            'median_case_speedup': statistics.median(a / b for a, b in zip(old, new)),
            'sum_case_medians_speedup': sum(old) / sum(new)}

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('raw', type=Path)
parser.add_argument('fixture', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
lines = args.raw.read_text().splitlines()
if not any('test result: ok. 1 passed' in line for line in lines):
    parser.error('benchmark test did not report success')
rows = [json.loads(line) for line in lines if line.startswith('{')]
fixture = json.loads(gzip.decompress(args.fixture.read_bytes()))
expected = [row['name'] for row in fixture['rows']]
if len(rows) != 16 or [r['name'] for r in rows] != expected or len(set(expected)) != 16:
    parser.error('unexpected row identities or order')
for row in rows:
    if any(len(row[key]) != 7 or any(n <= 0 for n in row[key]) for key in ('legacy_ns', 'reused_ns')):
        parser.error(f"invalid timing samples for {row['name']}")
    selected = row['selected_ranked_indices']
    if row['primary_count'] > len(selected) or len(selected) > 10 or len(set(selected)) != len(selected):
        parser.error(f"invalid selection for {row['name']}")
partial = [r for r in rows if r['primary_count'] < 10]
full = [r for r in rows if r['primary_count'] == 10]
report = {'fixture_sha256': sha(args.fixture), 'raw_sha256': sha(args.raw),
          'script_sha256': sha(__file__),
          'prune_source_sha256': sha('crates/chematic-3d/src/conformer_prune.rs'),
          'compact_source_sha256': sha('crates/chematic-3d/src/rdkit_embed/molecule/compact_ensemble.rs'),
          'rustc': subprocess.check_output(['rustc', '-V'], text=True).strip(),
          'platform': platform.platform(), 'repeats': 7, 'thresholds': [1.0, 0.5],
          'max_conformers': 10, 'candidate_count': 50,
          'scope': 'single-process wall time for pruning only; legacy emulated in same binary',
          'all': group(rows), 'primary_under_limit': group(partial), 'primary_at_limit': group(full),
          'rows': rows}
args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
print(json.dumps({k: report[k] for k in ('all', 'primary_under_limit', 'primary_at_limit')}, sort_keys=True))
