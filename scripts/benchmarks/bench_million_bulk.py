#!/usr/bin/env python3
"""Time chematic's bulk SMILES-in APIs on the million-row headline workloads.

``chematic.bulk.rdkit_tpsa``, ``chematic.bulk.rdkit_morgan`` and
``SmartsSet.get_matches_smiles`` are called on chunks of the corpus with a
fixed thread count. Only the calls are timed (reading lines and writing the
output are not). Each output line is the value column the per-row worker
(``bench_million_{op}.py``) writes, or ``ERROR`` for a row chematic does not
parse, so the two outputs can be compared row by row.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import resource
import time


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--op', choices=('smarts', 'morgan', 'tpsa'), required=True)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--patterns', type=Path)
    p.add_argument('--threads', type=int, required=True, help='0 = all cores')
    p.add_argument('--chunk', type=int, default=100_000)
    p.add_argument('--limit', type=int, default=1_000_000)
    a = p.parse_args()
    import chematic
    from importlib.metadata import version
    n_threads = None if a.threads == 0 else a.threads
    if a.op == 'smarts':
        patterns = json.loads(a.patterns.read_text())
        queries = chematic.SmartsSet(patterns)

        def compute(chunk):
            return queries.get_matches_smiles(chunk, n_threads=n_threads)

        def render(indices):
            return f'{sum(1 << i for i in indices):025x}'
    elif a.op == 'morgan':
        def compute(chunk):
            return chematic.bulk.rdkit_morgan(chunk, radius=2, nbits=2048, n_threads=n_threads)

        def render(fp):
            return hashlib.sha256(fp).hexdigest()
    else:
        def compute(chunk):
            return chematic.bulk.rdkit_tpsa(chunk, n_threads=n_threads)

        def render(tpsa):
            return f'{tpsa:.17g}'
    digest = hashlib.sha256()
    elapsed = rows = succeeded = 0
    with a.corpus.open('rb') as source, a.output.open('w') as out:
        done = False
        while not done:
            chunk = []
            for line in source:
                digest.update(line)
                chunk.append(line.decode().strip())
                rows += 1
                if rows == a.limit or len(chunk) == a.chunk:
                    break
            done = rows == a.limit or len(chunk) < a.chunk
            if not chunk:
                break
            start = time.perf_counter_ns()
            values = compute(chunk)
            elapsed += time.perf_counter_ns() - start
            for value in values:
                if value is None:
                    out.write('ERROR\n')
                else:
                    out.write(render(value) + '\n')
                    succeeded += 1
    if rows != a.limit:
        raise ValueError(f'corpus has {rows} rows, wanted {a.limit}')
    with a.output.open('rb') as f:
        output_sha = hashlib.file_digest(f, 'sha256').hexdigest()
    report = {'engine': f'chematic-bulk-{a.threads or "all"}t', 'version': version('chematic'),
              'rows': rows, 'success': succeeded, 'timed_ns': elapsed,
              'threads': a.threads, 'chunk': a.chunk,
              'peak_rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'platform': platform.platform(), 'python': platform.python_version(),
              'input_sha256': digest.hexdigest(), 'output_sha256': output_sha}
    a.output.with_suffix(a.output.suffix + '.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
