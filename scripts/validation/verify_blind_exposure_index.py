#!/usr/bin/env python3
"""Verify source coverage, hashes, row order and accounting of a prior index."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify(index, summary):
    s = json.loads(summary.read_text())
    if any(s.get(key) is not False for key in ('exposure_inventory_complete', 'candidate_source_read',
                                               'source_unused_attested', 'sealed_evaluation_ready')):
        raise ValueError('invalid attestation state')
    draft_path = ROOT / 'validation/manifests/posebusters-conformer-preflight-v1.json'
    draft = json.loads(draft_path.read_text())
    if digest(draft_path.read_bytes()) != s['draft_sha256']:
        raise ValueError('draft hash mismatch')
    for path, key in [('scripts/validation/blind_sdf_graph.py', 'graph_module_sha256'),
                      ('scripts/validation/blind_exposure_index.py', 'script_sha256')]:
        if digest((ROOT / path).read_bytes()) != s[key]:
            raise ValueError('script hash mismatch: ' + path)
    source_map = {item['path']: item['sha256'] for item in draft['exposure_sources']}
    if (len(source_map) != len(draft['exposure_sources']) or
            len(s['sources']) != len(source_map) or s['source_count'] != len(source_map)):
        raise ValueError('source inventory mismatch')
    for item in s['sources']:
        if source_map.pop(item['path'], None) != item['sha256']:
            raise ValueError('source mismatch')
        if digest((ROOT / item['path']).read_bytes()) != item['sha256']:
            raise ValueError('source bytes changed')
    if source_map:
        raise ValueError('source omitted')
    compressed = index.read_bytes()
    raw = gzip.decompress(compressed)
    if digest(compressed) != s['index_sha256'] or digest(raw) != s['index_uncompressed_sha256']:
        raise ValueError('index hash mismatch')
    counts, positions = defaultdict(Counter), defaultdict(list)
    for line in raw.splitlines():
        row = json.loads(line)
        name, status = row['source'], row['status']
        counts[name][status] += 1
        positions[name].append(row['record'])
        if status == 'indexed':
            counts[name]['scaffold:' + row['scaffold_status']] += 1
        elif status == 'refused':
            counts[name]['refused:' + row['reason']] += 1
        else:
            raise ValueError('unknown index status')
    expected = {item['path'] for item in s['sources']}
    if set(positions) != expected or sum(len(value) for value in positions.values()) != s['index_rows']:
        raise ValueError('unexpected row source or count')
    for item in s['sources']:
        name = item['path']
        if positions[name] != list(range(1, item['records'] + 1)) or dict(counts[name]) != item['counts']:
            raise ValueError('source row accounting mismatch: ' + name)
    return s['index_rows']


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--index', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    a = p.parse_args()
    print('verified rows:', verify(a.index, a.summary))


if __name__ == '__main__':
    main()
