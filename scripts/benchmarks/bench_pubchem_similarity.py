#!/usr/bin/env python3
"""Compare in-memory similarity searches on a prepared PubChem common set.

The corpus is a newline-delimited SMILES file, optionally gzipped. The query
JSON is a list of objects with position, cid and smiles fields. FPSim2's HDF5
index must already contain the same corpus in the same order, with mol_id equal
to the one-based row number. Index setup and query timing are reported
separately. See the accompanying benchmark record for selection and limits.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import platform
from pathlib import Path
import resource
import subprocess
import sys
import time


def worker(a: argparse.Namespace) -> dict:
    queries = json.loads(a.queries.read_text())
    if not queries:
        raise ValueError('empty query list')
    if len({q['position'] for q in queries}) != len(queries):
        raise ValueError('query positions must be unique')
    shift = (a.block * 3) % len(queries)
    queries = queries[shift:] + queries[:shift]
    if a.worker == 'fpsim2':
        from FPSim2 import FPSim2Engine
        start = time.perf_counter()
        index = FPSim2Engine(str(a.h5))
        setup = time.perf_counter() - start
        if len(index.fps) != a.limit:
            raise ValueError('FPSim2 index length differs from --limit')
    else:
        import chematic
        opn = gzip.open if a.corpus.suffix == '.gz' else open
        with opn(a.corpus, 'rt') as f:
            rows = [next(f).strip() for _ in range(a.limit)]
        start = time.perf_counter()
        index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp='rdkit_ecfp4')
        setup = time.perf_counter() - start
        if len(index) != a.limit or index.failed_indices():
            raise ValueError('chematic index incomplete')

    records = {}
    for threshold in (0.7, 0.9, 0.99, 1.0):
        measured = []
        for q in queries:
            start = time.perf_counter_ns()
            if a.worker == 'fpsim2':
                result = index.similarity(q['smiles'], threshold, n_workers=1)
            else:
                result = index.search_threshold(q['smiles'], threshold, k=a.limit)
            elapsed = time.perf_counter_ns() - start
            if len(result) > a.max_results:
                raise ValueError(f'query returned {len(result)} hits; raise --max-results if intended')
            if a.worker == 'fpsim2':
                hits = sorted((int(x['mol_id']) - 1, float(x['coeff'])) for x in result)
            else:
                hits = sorted((int(i), float(v)) for i, v in result)
            measured.append({'position': q['position'], 'cid': q['cid'],
                             'time_ns': elapsed, 'hits': hits})
        records[str(threshold)] = measured
    if a.worker != 'fpsim2':
        measured = []
        for q in queries:
            start = time.perf_counter_ns()
            hits = index.search(q['smiles'], k=10)
            elapsed = time.perf_counter_ns() - start
            measured.append({'position': q['position'], 'cid': q['cid'],
                             'time_ns': elapsed, 'hits': hits})
        records['top10'] = measured
    return {'arm': a.worker, 'block': a.block, 'rows': a.limit,
            'setup_seconds': setup, 'peak_rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'peak_rss_units': 'platform-dependent ru_maxrss', 'platform': platform.platform(),
            'records': records}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--queries', type=Path, required=True)
    p.add_argument('--h5', type=Path, required=True)
    p.add_argument('--base-site', type=Path)
    p.add_argument('--candidate-site', type=Path)
    p.add_argument('--fpsim2-site', type=Path)
    p.add_argument('--rdkit-site', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--limit', type=int, default=10_000_000)
    p.add_argument('--blocks', type=int, default=3)
    p.add_argument('--max-results', type=int, default=100_000)
    p.add_argument('--worker', choices=('base', 'candidate', 'fpsim2'))
    p.add_argument('--block', type=int, default=0)
    a = p.parse_args()
    if a.limit < 1 or a.blocks < 1 or a.max_results < 1:
        p.error('--limit, --blocks and --max-results must be positive')
    if a.worker:
        print(json.dumps(worker(a), separators=(',', ':')))
        return
    if not all((a.base_site, a.candidate_site, a.fpsim2_site, a.rdkit_site, a.output)):
        p.error('all four site paths and --output are required in driver mode')
    sites = {'base': str(a.base_site), 'candidate': str(a.candidate_site),
             'fpsim2': os.pathsep.join((str(a.fpsim2_site), str(a.rdkit_site)))}
    arms = list(sites)
    observations = []
    for block in range(a.blocks):
        for arm in arms[block % 3:] + arms[:block % 3]:
            env = os.environ.copy()
            env.update(PYTHONPATH=sites[arm], RAYON_NUM_THREADS='1',
                       OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
            cmd = [sys.executable, str(Path(__file__).resolve()), '--worker', arm,
                   '--block', str(block), '--corpus', str(a.corpus), '--queries', str(a.queries),
                   '--h5', str(a.h5), '--limit', str(a.limit), '--max-results', str(a.max_results)]
            completed = subprocess.run(cmd, env=env, text=True, capture_output=True, check=True)
            observations.append(json.loads(completed.stdout))
            temporary = a.output.with_suffix(a.output.suffix + '.tmp')
            temporary.write_text(json.dumps(observations, indent=2))
            temporary.replace(a.output)
            print(f'finished block {block}: {arm}', flush=True)


if __name__ == '__main__':
    main()
