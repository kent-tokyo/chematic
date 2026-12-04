"""Measure descriptors on fixed 3D SDF records in a fresh process."""
import gzip
import hashlib
import json
import resource
from pathlib import Path
import statistics
import sys
import time
import chematic

source = Path(sys.argv[1])
operation = sys.argv[2]
records = []
for block in gzip.open(source, 'rt').read().split('$$$$\n'):
    try:
        mol, _, coords = chematic.from_mol_block_with_coords_3d(block)
        if len(coords) >= 30:
            records.append(block)
    except ValueError:
        continue
    if len(records) == 31:
        break
if len(records) != 31:
    raise RuntimeError('insufficient valid molecules')
samples = []
for _ in range(7):
    batch = [chematic.from_mol_block_with_coords_3d(s) for s in records]
    start = time.perf_counter_ns()
    output = [getattr(mol, operation)(coords) for mol, _, coords in batch]
    samples.append((time.perf_counter_ns() - start) / len(batch))
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
if sys.platform != 'darwin':
    rss *= 1024  # Linux reports KiB; macOS reports bytes.
print(json.dumps({'ns': statistics.median(samples), 'peak_rss_bytes': rss, 'values': output, 'input_sha256': hashlib.sha256(''.join(records).encode()).hexdigest()}))
