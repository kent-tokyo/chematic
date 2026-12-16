#!/usr/bin/env python3
"""Run a reproducible single-process lane for one installed chematic wheel.

Run separately in isolated environments for each version; compare the JSON
outputs only when corpus, patterns, queries, threshold and host match. The
wheel's native extension is hashed against the installed extension before timing.
"""
import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import resource
import statistics
import sys
import time
import zipfile
from pathlib import Path

if __package__:
    from .path_utilities import paths_alias, read_sample
else:
    from path_utilities import paths_alias, read_sample

PATTERNS = ["c1ccccc1", "[OH]c", "C(=O)N", "[#7;R]", "[CX3](=O)[OX2H1]", "[NX3;H2,H1;!$(NC=O)]", "c1ccc2ccccc2c1", "[#6]~[#7]~[#6]=[#8]"]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def stats(samples):
    if not samples:
        return {'median_ms': None, 'p95_ms': None, 'samples': 0}
    ordered = sorted(samples)
    return {"median_ms": statistics.median(ordered), "p95_ms": ordered[math.ceil(len(ordered) * .95) - 1], "samples": len(ordered)}


def retain_search_result(first_hits, position, hits, repeat):
    """Keep only the first round while checking every later result."""
    if repeat == 0:
        first_hits.append(hits)
    elif hits != first_hits[position]:
        raise RuntimeError(f'search results changed between repeats at query {position}')


def read_corpus_sample(path, limit):
    return read_sample(path, limit, 'corpus')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--corpus', type=Path, required=True)
    ap.add_argument('--wheel', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--limit', type=int, default=10000)
    ap.add_argument('--queries', type=int, default=20)
    ap.add_argument('--repeats', type=int, default=3)
    ap.add_argument('--threshold', type=float, default=.9)
    a = ap.parse_args()
    if min(a.limit, a.queries, a.repeats) < 1 or not 0 <= a.threshold <= 1:
        ap.error('limit, queries, repeats must be positive and threshold in [0,1]')
    if paths_alias(a.output, a.corpus) or paths_alias(a.output, a.wheel):
        ap.error('output must not refer to the corpus or wheel')
    import chematic
    import chematic.chematic as native
    wheel = a.wheel.read_bytes()
    with zipfile.ZipFile(a.wheel) as z:
        entries = [n for n in z.namelist() if n.startswith('chematic/chematic.') and n.endswith(('.so', '.pyd'))]
        if len(entries) != 1 or digest(z.read(entries[0])) != digest(Path(native.__file__).read_bytes()):
            raise SystemExit('installed extension does not match the supplied wheel')
    rows, corpus_sha256 = read_corpus_sample(a.corpus, a.limit)
    if len(rows) < a.queries:
        ap.error('corpus must contain at least as many rows as queries')
    # Query positions span the entire input and are stable across versions.
    query_rows = [i * (len(rows) - 1) // max(a.queries - 1, 1) for i in range(a.queries)]
    query_smiles = [rows[i] for i in query_rows]
    t = time.perf_counter_ns()
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp='rdkit_ecfp4', population_sorted=True)
    build_ms = (time.perf_counter_ns() - t) / 1e6
    failed = list(index.failed_indices())
    timings, first_hits = [], []
    query_failed_indices = []
    for position, query in enumerate(query_smiles):
        try:
            chematic.from_smiles(query)
        except ValueError:
            query_failed_indices.append(position)
    query_failed_set = set(query_failed_indices)
    for repeat in range(a.repeats):
        for position, query in enumerate(query_smiles):
            if position in query_failed_set:
                retain_search_result(first_hits, position, None, repeat)
                continue
            t = time.perf_counter_ns()
            hits = index.search_threshold(query, a.threshold, k=len(index))
            timings.append((time.perf_counter_ns() - t) / 1e6)
            retain_search_result(first_hits, position, hits, repeat)
    queries = chematic.SmartsSet(PATTERNS)
    parse_failures, decisions = [], []
    t = time.perf_counter_ns()
    for i, smiles in enumerate(rows):
        try:
            mol = chematic.from_smiles(smiles)
        except ValueError:
            parse_failures.append(i)
            decisions.append(None)
            continue
        decisions.append(queries.get_matches(mol))
    smarts_ms = (time.perf_counter_ns() - t) / 1e6
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes; Linux reports KiB.
    rss_bytes = rss if sys.platform == 'darwin' else rss * 1024
    result = {
        'schema': 'chematic-published-wheel-comparison/1',
        'version': importlib.metadata.version('chematic'), 'wheel_sha256': digest(wheel),
        'native_sha256': digest(Path(native.__file__).read_bytes()),
        'python': sys.version, 'platform': platform.platform(), 'machine': platform.machine(),
        'cpu_count': os.cpu_count(), 'thread_settings': {k: os.environ.get(k) for k in ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS')},
        'corpus_sha256': corpus_sha256, 'corpus_path': str(a.corpus), 'rows': len(rows),
        'patterns': PATTERNS, 'query_rows': query_rows, 'threshold': a.threshold,
        'index_build_ms': build_ms, 'index_rows': len(index), 'failed_indices': failed,
        'search_ms': stats(timings), 'search_samples_ms': timings,
        'query_failed_indices': query_failed_indices, 'search_results': first_hits,
        'smarts_parse_and_match_ms': smarts_ms, 'smarts_decisions': decisions,
        'parse_failed_indices': parse_failures, 'peak_rss_bytes': rss_bytes,
    }
    a.output.write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print(json.dumps({k: result[k] for k in ('version', 'rows', 'index_build_ms', 'search_ms', 'smarts_parse_and_match_ms', 'peak_rss_bytes')}))


if __name__ == '__main__':
    main()
