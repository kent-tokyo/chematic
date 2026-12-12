#!/usr/bin/env python3
"""Measure one build or reload process for a Python prepared-index snapshot.

Run builds and reloads in separate, sequential processes on the same host. This
records complete query results for exact comparison; the caller must pin the
installed wheel and record its hash separately.
"""
import argparse
import hashlib
import importlib.metadata
import io
import json
import math
import os
import platform
import resource
import statistics
import sys
import time
from pathlib import Path

import chematic


def paths_alias(first, second):
    # resolve() catches relative paths and symlinks, samefile catches hard links.
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def read_input_sample(path, limit):
    # Hash the complete source but retain only the requested sample. Universal
    # newlines preserve the previous bytes.splitlines behavior for CR/LF input.
    rows = []
    with path.open('rb') as source:
        before = os.fstat(source.fileno())
        digest = hashlib.file_digest(source, 'sha256').hexdigest()
        source.seek(0)
        with io.TextIOWrapper(source, encoding='utf-8', errors='surrogateescape', newline=None) as text:
            for line in text:
                fields = line.encode('utf-8', errors='surrogateescape').split()
                if fields:
                    rows.append(fields[0].decode('utf-8'))
                    if len(rows) == limit:
                        break
            after = os.fstat(text.buffer.fileno())
        identity = lambda stat: (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        if identity(before) != identity(after):
            raise RuntimeError('input changed while reading the benchmark sample')
    return rows, digest


def summarize_query_timings(samples):
    values = sorted(value for value in samples if value is not None)
    if not values:
        return {'samples': 0, 'median_ms': None, 'p95_ms': None}
    return {'samples': len(values), 'median_ms': statistics.median(values),
            'p95_ms': values[math.ceil(len(values) * 0.95) - 1]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--phase', choices=('build', 'load'), required=True)
    p.add_argument('--input', type=Path, required=True)
    p.add_argument('--snapshot', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--limit', type=int, default=10000)
    p.add_argument('--queries', type=int, default=20)
    p.add_argument('--threshold', type=float, default=0.9)
    a = p.parse_args()
    if a.limit < 1 or a.queries < 1 or not 0 <= a.threshold <= 1:
        p.error('limit and queries must be positive; threshold must be in [0,1]')
    if any(paths_alias(first, second) for first, second in (
        (a.input, a.snapshot), (a.input, a.output), (a.snapshot, a.output),
    )):
        p.error('input, snapshot, and output paths must refer to different files')
    rows, input_sha256 = read_input_sample(a.input, a.limit)
    if len(rows) < a.queries:
        p.error('fewer input records than queries')
    start = time.perf_counter_ns()
    if a.phase == 'build':
        index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp='rdkit_ecfp4', population_sorted=True)
        build_ms = (time.perf_counter_ns() - start) / 1e6
        start = time.perf_counter_ns()
        index.save_snapshot(a.snapshot)
        save_ms = (time.perf_counter_ns() - start) / 1e6
        load_ms = None
    else:
        index = chematic.PreparedFingerprintIndex.load_snapshot(a.snapshot, max_entries=len(rows))
        load_ms = (time.perf_counter_ns() - start) / 1e6
        build_ms = save_ms = None
    failed = index.failed_indices()
    failed_set = set(failed)
    expected = [s for i, s in enumerate(rows) if i not in failed_set]
    if len(expected) != len(index) or any(index.get_smiles(i) != s for i, s in enumerate(expected)):
        raise RuntimeError('loaded index does not correspond to input rows')
    positions = [i * (len(rows) - 1) // max(a.queries - 1, 1) for i in range(a.queries)]
    hits = []
    query_timings = []
    for pos in positions:
        if pos in failed_set:
            hits.append(None)
            query_timings.append(None)
        else:
            start = time.perf_counter_ns()
            hits.append(index.search_threshold(rows[pos], a.threshold, k=len(index)))
            query_timings.append((time.perf_counter_ns() - start) / 1e6)
    with a.snapshot.open("rb") as snapshot_file:
        snapshot_sha256 = hashlib.file_digest(snapshot_file, "sha256").hexdigest()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result = {
        'schema': 'chematic-python-snapshot-bench/1', 'phase': a.phase,
        'version': importlib.metadata.version('chematic'), 'python': sys.version,
        'platform': platform.platform(), 'machine': platform.machine(),
        'thread_settings': {k: os.environ.get(k) for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS')},
        'input_sha256': input_sha256, 'input_rows': len(rows),
        'query_rows': positions, 'threshold': a.threshold, 'fp': 'rdkit_ecfp4',
        'indexed': len(index), 'failed_indices': failed, 'results': hits,
        'query_samples_ms': query_timings, 'query_ms': summarize_query_timings(query_timings),
        'snapshot_bytes': a.snapshot.stat().st_size,
        'snapshot_sha256': snapshot_sha256,
        'build_ms': build_ms, 'save_ms': save_ms, 'load_ms': load_ms,
        'peak_rss_bytes': rss if sys.platform == 'darwin' else rss * 1024,
    }
    a.output.write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print(json.dumps({k: result[k] for k in ('phase', 'indexed', 'build_ms', 'save_ms', 'load_ms', 'peak_rss_bytes')}))


if __name__ == '__main__':
    main()
