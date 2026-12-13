#!/usr/bin/env python3
"""Reproduce threshold-1.0 search latency in isolated, version-pinned processes.

Run ``run`` under each environment, then ``compare`` on the resulting JSON.
The supplied wheel is hashed for provenance but cannot prove that it was the
artifact installed in the environment. Use fresh environments and retain the
wheel installation logs. This measures warm in-memory Python API calls, not
cold-start or disk-backed search. Corpus lines begin with a SMILES token.
"""
from __future__ import annotations

import argparse
import bisect
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import random
import resource
import statistics
import sys
import time

try:
    from .path_utilities import paths_alias, read_sample
except ImportError:
    from path_utilities import paths_alias, read_sample

SCHEMA = 'chematic-exact-match-bench/1'
THREAD_KEYS = ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')


def file_sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write_new(path, value, inputs):
    if any(paths_alias(path, item) for item in inputs):
        raise ValueError('output aliases an input')
    # Never truncate a previous result, even on a failed serialization.
    encoded = json.dumps(value, allow_nan=False, separators=(',', ':')) + '\n'
    with path.open('x', encoding='utf-8') as stream:
        stream.write(encoded)


def summarize(values):
    ordered = sorted(values)
    if not ordered:
        raise ValueError('no timings')
    return {'count': len(ordered), 'median_ns': statistics.median(ordered),
            'p95_ns': ordered[math.ceil(len(ordered) * .95) - 1],
            'min_ns': ordered[0], 'max_ns': ordered[-1]}


def validate_hits(hits, corpus_rows):
    ids = []
    for result_id, score in hits:
        if isinstance(result_id, bool) or not isinstance(result_id, int) or not 0 <= result_id < corpus_rows:
            raise ValueError('invalid result ID')
        if not math.isfinite(score) or score != 1.0:
            raise ValueError('threshold-1.0 search returned an invalid score')
        ids.append(result_id)
    if len(ids) != len(set(ids)):
        raise ValueError('duplicate result ID')
    # Fixed-width big-endian encoding is unambiguous and independent of JSON.
    def digest(values):
        h = hashlib.sha256()
        for value in values:
            h.update(value.to_bytes(8, 'big'))
        return h.hexdigest()
    return {'count': len(ids), 'id_set_sha256': digest(sorted(ids)),
            'ordered_ids_sha256': digest(ids)}


def select_positions(total, failed, count, seed):
    rejected = sorted(failed)
    if len(set(rejected)) != len(rejected) or any(i < 0 or i >= total for i in rejected):
        raise ValueError('invalid failed indices')
    if count > total - len(rejected):
        raise ValueError('fewer valid rows than requested queries')
    # Sample compact valid ranks without allocating an integer for every row.
    ranks = random.Random(seed).sample(range(total - len(rejected)), count)
    positions = []
    for rank in ranks:
        low, high = rank, rank + len(rejected)
        while low < high:
            middle = (low + high) // 2
            if middle - bisect.bisect_right(rejected, middle) < rank:
                low = middle + 1
            else:
                high = middle
        positions.append(low)
    return positions


def run(a):
    import chematic
    if any(os.environ.get(key) != '1' for key in THREAD_KEYS):
        raise ValueError('set RAYON_NUM_THREADS, OMP_NUM_THREADS and OPENBLAS_NUM_THREADS to 1')
    if min(a.limit, a.queries, a.repeats, a.max_hits) < 1 or a.warmups < 0:
        raise ValueError('limit, queries, repeats and max-hits must be positive; warmups nonnegative')
    if paths_alias(a.output, a.corpus) or paths_alias(a.output, a.wheel):
        raise ValueError('output aliases an input')
    if a.output.exists():
        raise ValueError('output already exists')
    wheel_sha = file_sha(a.wheel)
    rows, corpus_sha = read_sample(a.corpus, a.limit, 'corpus')
    if len(rows) != a.limit:
        raise ValueError('corpus contains fewer nonempty rows than --limit')
    start = time.perf_counter_ns()
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp='rdkit_ecfp4')
    build_ns = time.perf_counter_ns() - start
    failed = list(index.failed_indices())
    if len(set(failed)) != len(failed) or any(not 0 <= i < len(rows) for i in failed):
        raise ValueError('index returned invalid failed indices')
    if len(index) + len(failed) != len(rows):
        raise ValueError('index row accounting mismatch')
    positions = select_positions(len(rows), failed, a.queries, a.seed)
    # Warmups and timed rounds use the same workload, but warmups are excluded.
    timings = {str(p): [] for p in positions}
    results = {}
    for cycle in range(a.warmups + a.repeats):
        order = positions.copy()
        random.Random(a.seed + cycle).shuffle(order)
        for position in order:
            start = time.perf_counter_ns()
            hits = index.search_threshold(rows[position], 1.0, k=len(index))
            elapsed = time.perf_counter_ns() - start
            if len(hits) > a.max_hits:
                raise ValueError('result exceeds --max-hits; no output written')
            result = validate_hits(hits, len(rows))
            key = str(position)
            if key in results and results[key] != result:
                raise ValueError('query results changed between repetitions')
            results[key] = result
            if cycle >= a.warmups:
                timings[key].append(elapsed)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    output = {'schema': SCHEMA, 'version': importlib.metadata.version('chematic'),
              'wheel_sha256': wheel_sha, 'wheel_name': a.wheel.name,
              'wheel_provenance': 'supplied file; installation not verified',
              'python': sys.version, 'platform': platform.platform(), 'machine': platform.machine(),
              'threads': {key: os.environ[key] for key in THREAD_KEYS},
              'corpus_sha256': corpus_sha, 'rows': len(rows), 'indexed': len(index),
              'failed_indices': failed, 'fingerprint': 'rdkit_ecfp4', 'threshold': 1.0,
              'positions': positions, 'seed': a.seed, 'warmups': a.warmups,
              'repeats': a.repeats, 'max_hits': a.max_hits, 'build_ns': build_ns,
              'peak_rss_bytes': rss if sys.platform == 'darwin' else rss * 1024,
              'results': results, 'timings_ns': timings,
              'timing_summary': summarize([v for values in timings.values() for v in values])}
    write_new(a.output, output, (a.corpus, a.wheel))


def compare(base, candidate):
    keys = ('schema', 'corpus_sha256', 'rows', 'indexed', 'failed_indices', 'fingerprint',
            'threshold', 'positions', 'seed', 'warmups', 'repeats', 'max_hits', 'threads',
            'platform', 'machine', 'python')
    if any(base.get(k) != candidate.get(k) for k in keys) or base.get('schema') != SCHEMA:
        raise ValueError('benchmark conditions differ')
    positions = base['positions']
    if not positions or len(set(positions)) != len(positions):
        raise ValueError('query positions are empty or duplicated')
    expected = {str(p) for p in positions}
    for item in (base, candidate):
        if set(item['results']) != expected or set(item['timings_ns']) != expected:
            raise ValueError('incomplete query coverage')
        for result in item['results'].values():
            if type(result.get('count')) is not int or not 0 <= result['count'] <= item['indexed']:
                raise ValueError('invalid result count')
            for key in ('id_set_sha256', 'ordered_ids_sha256'):
                digest = result.get(key)
                if not isinstance(digest, str) or len(digest) != 64 or any(c not in '0123456789abcdef' for c in digest):
                    raise ValueError('invalid result digest')
        for samples in item['timings_ns'].values():
            if len(samples) != item['repeats'] or any(type(x) is not int or x <= 0 for x in samples):
                raise ValueError('invalid timing samples')
    mismatches = [p for p in positions if base['results'][str(p)] != candidate['results'][str(p)]]
    paired = [statistics.median(base['timings_ns'][str(p)]) /
              statistics.median(candidate['timings_ns'][str(p)]) for p in positions]
    return {'schema': 'chematic-exact-match-comparison/1',
            'base_version': base['version'], 'candidate_version': candidate['version'],
            'base_wheel_sha256': base['wheel_sha256'], 'candidate_wheel_sha256': candidate['wheel_sha256'],
            'query_count': len(positions), 'mismatched_positions': mismatches,
            'base_timing_ns': summarize([v for x in base['timings_ns'].values() for v in x]),
            'candidate_timing_ns': summarize([v for x in candidate['timings_ns'].values() for v in x]),
            'median_paired_query_ratio': statistics.median(paired)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    r = sub.add_parser('run')
    r.add_argument('--corpus', type=Path, required=True)
    r.add_argument('--wheel', type=Path, required=True)
    r.add_argument('--output', type=Path, required=True)
    r.add_argument('--limit', type=int, required=True)
    r.add_argument('--queries', type=int, default=100)
    r.add_argument('--repeats', type=int, default=5)
    r.add_argument('--warmups', type=int, default=1)
    r.add_argument('--max-hits', type=int, default=100000)
    r.add_argument('--seed', type=int, default=42)
    c = sub.add_parser('compare')
    c.add_argument('--base', type=Path, required=True)
    c.add_argument('--candidate', type=Path, required=True)
    c.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.command == 'run':
        run(args)
    else:
        base = json.loads(args.base.read_text(encoding='utf-8'))
        candidate = json.loads(args.candidate.read_text(encoding='utf-8'))
        result = compare(base, candidate)
        write_new(args.output, result, (args.base, args.candidate))
        if result['mismatched_positions']:
            raise SystemExit('search results differ; see output')


if __name__ == '__main__':
    main()
