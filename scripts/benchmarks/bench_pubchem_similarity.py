#!/usr/bin/env python3
"""Compare in-memory similarity searches on a prepared PubChem common set.

The corpus is a newline-delimited SMILES file, optionally gzipped. The query
JSON is a list of objects with position, cid and smiles fields. FPSim2's HDF5
index must already contain the same corpus in the same order, with mol_id equal
to the one-based row number. Index setup and query timing are reported
separately. See the accompanying benchmark record for selection and limits.

The driver hashes the raw input files before starting workers; for a gzip
corpus this is the compressed-byte hash. Hashing reads the entire FPSim2 file
and can warm filesystem caches, so setup timings are not cold-cache evidence.
Matching lengths and recorded hashes do not prove that the FPSim2 index was
constructed from the supplied corpus. Verify index provenance separately.
Existing output is protected unless --force is supplied.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import hashlib
import tempfile
import importlib.metadata
import os
import operator
import platform
from pathlib import Path
import resource
import subprocess
import sys
import time


def validate_queries(value, limit):
    """Validate query identities before importing any benchmark engine."""
    if not isinstance(value, list) or not value:
        raise ValueError("queries must be a nonempty JSON array")
    positions = set()
    for i, q in enumerate(value):
        if not isinstance(q, dict):
            raise ValueError(f"query {i} must be an object")
        position = q.get("position")
        if type(position) is not int or not 0 <= position < limit:
            raise ValueError(f"query {i} position must be an integer in [0, limit)")
        if position in positions:
            raise ValueError("query positions must be unique")
        positions.add(position)
        if type(q.get("cid")) is not int or q["cid"] <= 0:
            raise ValueError(f"query {i} cid must be a positive integer")
        smiles = q.get("smiles")
        if not isinstance(smiles, str) or not smiles or smiles != smiles.strip() or any(c.isspace() for c in smiles):
            raise ValueError(f"query {i} must contain one nonempty SMILES token")
    return value


def validate_hits(result, limit):
    """Reject duplicate IDs and malformed scores without changing hit order."""
    seen = set()
    hits = []
    for raw_id, raw_score in result:
        if isinstance(raw_id, bool):
            raise ValueError(f"hit ID is not an integer: {raw_id!r}")
        try:
            index = operator.index(raw_id)
        except TypeError as error:
            raise ValueError(f"hit ID is not an integer: {raw_id!r}") from error
        score = float(raw_score)
        if index < 0 or index >= limit:
            raise ValueError(f"hit ID {index} is outside the indexed corpus")
        if index in seen:
            raise ValueError(f"duplicate hit ID {index}")
        if not math.isfinite(score) or not 0.0 <= score <= 1.0:
            raise ValueError(f"invalid similarity score {score}")
        seen.add(index)
        hits.append((index, score))
    return hits


def same_file(a, b):
    if a.resolve() == b.resolve():
        return True
    try:
        return os.path.samefile(a, b)
    except FileNotFoundError:
        return False


def validate_output(output, protected, force):
    if any(same_file(output, path) for path in protected):
        raise ValueError("output aliases an input file")
    if output.exists() and not force:
        raise ValueError("output exists; pass --force to replace it")
    if not output.parent.is_dir():
        raise ValueError("output parent directory does not exist")


def atomic_write_json(path, value):
    """Publish each completed observation without fixed-name temp collisions."""
    name = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.", delete=False) as f:
            name = f.name
            json.dump(value, f, indent=2, allow_nan=False)
            f.flush()
            os.fsync(f.fileno())
        os.replace(name, path)
        name = None
    finally:
        if name is not None:
            os.unlink(name)


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def package_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def worker(a: argparse.Namespace) -> dict:
    queries = validate_queries(json.loads(a.queries.read_text(encoding='utf-8')), a.limit)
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
        with opn(a.corpus, 'rt', encoding='utf-8') as f:
            rows = []
            for i in range(a.limit):
                line = f.readline()
                if not line:
                    raise ValueError(f'corpus ended at row {i}; expected {a.limit}')
                smiles = line.strip()
                if not smiles or any(c.isspace() for c in smiles):
                    raise ValueError(f'invalid SMILES token at corpus row {i}')
                rows.append(smiles)
        for q in queries:
            if rows[q['position']] != q['smiles']:
                raise ValueError(f"query SMILES differs from corpus row {q['position']}")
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
                hits = sorted(validate_hits(((x['mol_id'] - 1, x['coeff']) for x in result), a.limit))
            else:
                hits = sorted(validate_hits(result, a.limit))
            measured.append({'position': q['position'], 'cid': q['cid'],
                             'time_ns': elapsed, 'hits': hits})
        records[str(threshold)] = measured
    if a.worker != 'fpsim2':
        measured = []
        for q in queries:
            start = time.perf_counter_ns()
            hits = index.search(q['smiles'], k=10)
            elapsed = time.perf_counter_ns() - start
            if len(hits) > a.max_results:
                raise ValueError(f'query returned {len(hits)} hits; raise --max-results if intended')
            hits = validate_hits(hits, a.limit)
            measured.append({'position': q['position'], 'cid': q['cid'],
                             'time_ns': elapsed, 'hits': hits})
        records['top10'] = measured
    return {'arm': a.worker, 'block': a.block, 'rows': a.limit,
            'setup_seconds': setup, 'peak_rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'peak_rss_units': 'bytes' if sys.platform == 'darwin' else 'KiB' if sys.platform.startswith('linux') else 'platform-dependent ru_maxrss', 'platform': platform.platform(),
            'python_version': platform.python_version(),
            'packages': {name: package_version(name) for name in ('chematic', 'rdkit', 'FPSim2')},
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
    p.add_argument('--force', action='store_true', help='replace an existing output file')
    p.add_argument('--worker-timeout', type=float, default=0, help='worker timeout in seconds; 0 disables')
    a = p.parse_args()
    if a.limit < 1 or a.blocks < 1 or a.max_results < 1 or a.block < 0:
        p.error('--limit, --blocks and --max-results must be positive and --block nonnegative')
    if not math.isfinite(a.worker_timeout) or a.worker_timeout < 0:
        p.error('--worker-timeout must be finite and nonnegative')
    if a.worker:
        print(json.dumps(worker(a), separators=(',', ':')))
        return
    if not all((a.base_site, a.candidate_site, a.fpsim2_site, a.rdkit_site, a.output)):
        p.error('all four site paths and --output are required in driver mode')
    try:
        validate_output(a.output, (a.corpus, a.queries, a.h5), a.force)
        validate_queries(json.loads(a.queries.read_text(encoding='utf-8')), a.limit)
    except (OSError, ValueError) as error:
        p.error(str(error))
    input_hashes = {'corpus_sha256': file_sha256(a.corpus), 'queries_sha256': file_sha256(a.queries), 'h5_sha256': file_sha256(a.h5)}
    sites = {'base': str(a.base_site), 'candidate': str(a.candidate_site),
             'fpsim2': os.pathsep.join((str(a.fpsim2_site), str(a.rdkit_site)))}
    arms = list(sites)
    observations = []
    for block in range(a.blocks):
        for arm in arms[block % 3:] + arms[:block % 3]:
            env = os.environ.copy()
            env.update(PYTHONPATH=sites[arm], PYTHONNOUSERSITE='1', RAYON_NUM_THREADS='1',
                       OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
            cmd = [sys.executable, str(Path(__file__).resolve()), '--worker', arm,
                   '--block', str(block), '--corpus', str(a.corpus), '--queries', str(a.queries),
                   '--h5', str(a.h5), '--limit', str(a.limit), '--max-results', str(a.max_results)]
            completed = subprocess.run(cmd, env=env, text=True, capture_output=True, check=True,
                                       timeout=a.worker_timeout or None)
            observation = json.loads(completed.stdout)
            if observation.get('arm') != arm or observation.get('block') != block or observation.get('rows') != a.limit:
                raise ValueError('worker returned inconsistent arm, block, or corpus length')
            observation['input_hashes'] = input_hashes
            observations.append(observation)
            atomic_write_json(a.output, observations)
            print(f'finished block {block}: {arm}', flush=True)


if __name__ == '__main__':
    main()
