#!/usr/bin/env python3
"""Measure top-k queries on a prepared corpus in the installed chematic.

Run each version in a fresh process with RAYON_NUM_THREADS=1 and
OMP_NUM_THREADS=1, alternating version order. Compare the result digests
before interpreting timings. The dataset directory must contain db.smi and
queries.json from bench_search_scale.py prepare. Files are read-only. RSS and
latencies include the Python harness; page cache and machine load are not
controlled. A digest match is not an independent correctness oracle. Requires
Python 3.11 or newer on Linux or macOS.
"""
import argparse
import hashlib
import json
import os
import platform
import resource
import statistics
import sys
import time
from datetime import datetime, timezone
from pathlib import Path


def digest_file(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--expected-rows', type=int, default=1_000_000)
    parser.add_argument('--repeats', type=int, default=3)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('output already exists')
    if args.expected_rows < 1 or args.repeats < 1:
        raise ValueError('expected rows and repeats must be positive')
    if os.environ.get('RAYON_NUM_THREADS') != '1' or os.environ.get('OMP_NUM_THREADS') != '1':
        raise ValueError('set RAYON_NUM_THREADS=1 and OMP_NUM_THREADS=1')
    import chematic
    db = args.dataset / 'db.smi'
    query_file = args.dataset / 'queries.json'
    db_hash = digest_file(db)
    query_hash = digest_file(query_file)
    rows = db.read_text(encoding='utf-8').splitlines()
    queries = [v['smiles'] for v in json.loads(query_file.read_text(encoding='utf-8'))['queries']]
    if len(rows) != args.expected_rows or not queries:
        raise ValueError('unexpected corpus size or empty query set')
    start = time.perf_counter()
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp='rdkit_ecfp4', threads=1)
    build = time.perf_counter() - start
    rejected = index.failed_indices()
    if rejected:
        raise ValueError(f"index rejected {len(rejected)} corpus rows")
    results = {}
    for threshold in (0.3, 0.5, 0.7, 0.9, 1.0):
        times, hits, per_query = [], [], []
        for query in queries:
            index.search_threshold(query, threshold, k=10)
            query_times = []
            for repetition in range(args.repeats):
                start = time.perf_counter_ns()
                found = index.search_threshold(query, threshold, k=10)
                elapsed = (time.perf_counter_ns() - start) / 1e6
                times.append(elapsed)
                query_times.append(elapsed)
                if repetition == 0:
                    hits.append(found)
                elif found != hits[-1]:
                    raise ValueError('query results changed between repetitions')
            per_query.append(query_times)
        times.sort()
        results[str(threshold)] = {
            'median_ms': statistics.median(times),
            'p95_ms': times[(95 * len(times) + 99) // 100 - 1],
            'samples': len(times), 'per_query_ms': per_query, 'hits': hits,
            'hits_sha256': hashlib.sha256(json.dumps(hits, separators=(',', ':')).encode()).hexdigest(),
        }
    if digest_file(db) != db_hash or digest_file(query_file) != query_hash:
        raise ValueError('input changed during measurement')
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    report = {
        'version': chematic.__version__, 'checked_at': datetime.now(timezone.utc).isoformat(),
        'python': sys.version, 'platform': platform.platform(), 'processor': platform.processor(),
        'rows': len(rows), 'db_sha256': db_hash, 'queries': len(queries), 'queries_sha256': query_hash,
        'repeats_per_query': args.repeats, 'threads': 1, 'cache_state': 'uncontrolled',
        'rejected_rows': len(rejected),
        'build_seconds': build, 'peak_rss_kib': rss // 1024 if sys.platform == 'darwin' else rss,
        'conditions': results,
    }
    with args.output.open('x', encoding='utf-8') as output:
        json.dump(report, output, indent=2)
        output.write('\n')
    print(json.dumps({'output': str(args.output), 'version': report['version']}))


if __name__ == '__main__':
    main()
