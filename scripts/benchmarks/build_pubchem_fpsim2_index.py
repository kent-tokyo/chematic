#!/usr/bin/env python3
"""Build a sorted FPSim2 index from a prepared newline-delimited SMILES file.

A ten-million-entry index can require multiple GiB of temporary disk space
while sorting. Monitor available space throughout the build. Existing files
are never overwritten by this script.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import time


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--metadata', type=Path, required=True)
    p.add_argument('--limit', type=int, default=10_000_000)
    a = p.parse_args()
    if a.limit < 1:
        p.error('--limit must be positive')
    temporary = Path(str(a.output) + '_tmp')
    if a.output.exists() or temporary.exists() or a.metadata.exists():
        raise FileExistsError('output, metadata, or FPSim2 temporary path already exists')
    from FPSim2.io import create_db_file
    import FPSim2
    import rdkit
    from rdkit import RDLogger
    import tables

    RDLogger.DisableLog('rdApp.*')
    def source():
        opn = gzip.open if a.corpus.suffix == '.gz' else open
        with opn(a.corpus, 'rt') as f:
            for i in range(a.limit):
                line = f.readline()
                if not line:
                    raise ValueError(f'corpus ended after {i} rows')
                yield line.strip(), i + 1

    started = time.perf_counter()
    create_db_file(source(), str(a.output), 'smiles', 'Morgan', {'radius': 2, 'fpSize': 2048})
    elapsed = time.perf_counter() - started
    with tables.open_file(a.output, 'r') as f:
        count = int(f.root.fps.nrows)
    if count != a.limit:
        raise ValueError(f'FPSim2 indexed {count} rows, expected {a.limit}')
    with a.output.open('rb') as f:
        sha = hashlib.file_digest(f, 'sha256').hexdigest()
    metadata = {'rows': count, 'build_seconds': elapsed, 'bytes': a.output.stat().st_size,
                'sha256': sha, 'peak_rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                'rdkit': rdkit.__version__, 'fpsim2': FPSim2.__version__}
    a.metadata.write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata))


if __name__ == '__main__':
    main()
