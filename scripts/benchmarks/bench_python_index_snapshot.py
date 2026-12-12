#!/usr/bin/env python3
"""Measure one build or reload process for a Python prepared-index snapshot.

Run builds and reloads in separate, sequential processes on the same host. This
records complete query results for exact comparison; the caller must pin the
installed wheel and record its hash separately.
"""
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


def paths_alias(first, second):
    # resolve() catches relative paths and symlinks, samefile catches hard links.
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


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
    raw = a.input.read_bytes()
    rows = [line.split()[0].decode() for line in raw.splitlines() if line.strip()][:a.limit]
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
    for pos in positions:
        if pos in failed_set:
            hits.append(None)
        else:
            hits.append(index.search_threshold(rows[pos], a.threshold, k=len(index)))
    with a.snapshot.open("rb") as snapshot_file:
        snapshot_sha256 = hashlib.file_digest(snapshot_file, "sha256").hexdigest()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result = {
        'schema': 'chematic-python-snapshot-bench/1', 'phase': a.phase,
        'version': importlib.metadata.version('chematic'), 'python': sys.version,
        'platform': platform.platform(), 'machine': platform.machine(),
        'thread_settings': {k: os.environ.get(k) for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS')},
        'input_sha256': hashlib.sha256(raw).hexdigest(), 'input_rows': len(rows),
        'query_rows': positions, 'threshold': a.threshold, 'fp': 'rdkit_ecfp4',
        'indexed': len(index), 'failed_indices': failed, 'results': hits,
        'snapshot_bytes': a.snapshot.stat().st_size,
        'snapshot_sha256': snapshot_sha256,
        'build_ms': build_ms, 'save_ms': save_ms, 'load_ms': load_ms,
        'peak_rss_bytes': rss if sys.platform == 'darwin' else rss * 1024,
    }
    a.output.write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print(json.dumps({k: result[k] for k in ('phase', 'indexed', 'build_ms', 'save_ms', 'load_ms', 'peak_rss_bytes')}))


if __name__ == '__main__':
    main()
