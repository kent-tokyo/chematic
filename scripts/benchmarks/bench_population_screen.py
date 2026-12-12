#!/usr/bin/env python3
"""Profile population-screen candidate bounds and exact results on one input."""
import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import resource
import sys
import time
from pathlib import Path

import chematic


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--limit', type=int, default=10000)
    p.add_argument('--queries', type=int, default=20)
    p.add_argument('--repeats', type=int, default=3)
    a = p.parse_args()
    if min(a.limit, a.queries, a.repeats) < 1:
        p.error('limit, queries and repeats must be positive')
    raw = a.input.read_bytes()
    rows = [line.split()[0].decode('utf-8') for line in raw.splitlines() if line.strip()][:a.limit]
    if len(rows) < a.queries:
        p.error('fewer rows than requested queries')
    start = time.perf_counter_ns()
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp='rdkit_ecfp4', population_sorted=True)
    build_ms = (time.perf_counter_ns() - start) / 1e6
    failed = index.failed_indices()
    failed_set = set(failed)
    positions = [i * (len(rows) - 1) // max(a.queries - 1, 1) for i in range(a.queries)]
    records = []
    for threshold in (0.7, 0.9, 1.0):
        for position in positions:
            if position in failed_set:
                records.append({'query_row': position, 'threshold': threshold, 'status': 'rejected'})
                continue
            query = rows[position]
            upper = index.population_screen_count(query, threshold)
            samples, first = [], None
            for _ in range(a.repeats):
                t = time.perf_counter_ns()
                hits = index.search_threshold(query, threshold, k=len(index))
                samples.append((time.perf_counter_ns() - t) / 1e6)
                if first is not None and hits != first:
                    raise RuntimeError('query results changed between repeats')
                first = hits
            if len(first) > upper:
                raise RuntimeError('result count exceeds population-screen bound')
            records.append({'query_row': position, 'threshold': threshold, 'status': 'ok',
                            'population_candidates': upper, 'hits': first, 'search_samples_ms': samples})
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result = {'schema': 'chematic-population-screen-pilot/1', 'version': importlib.metadata.version('chematic'),
              'python': sys.version, 'platform': platform.platform(), 'machine': platform.machine(),
              'thread_settings': {k: os.environ.get(k) for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS')},
              'input_sha256': hashlib.sha256(raw).hexdigest(), 'input_rows': len(rows),
              'index_size': len(index), 'failed_indices': failed, 'query_rows': positions,
              'profile': 'rdkit_ecfp4', 'build_ms': build_ms, 'repeats': a.repeats,
              'peak_rss_bytes': rss if sys.platform == 'darwin' else rss * 1024, 'records': records}
    a.output.write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print(json.dumps({'rows': len(rows), 'indexed': len(index), 'failed': len(failed), 'queries': len(records)}))


if __name__ == '__main__':
    main()
