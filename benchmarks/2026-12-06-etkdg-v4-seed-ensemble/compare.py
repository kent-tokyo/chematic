"""Compare explicit-seed batches with the same independent single calls."""
import hashlib
import json
import platform
import random
import statistics
import sys
import time
from pathlib import Path

import chematic
import chematic.chematic as extension

root = Path(__file__).resolve().parents[2]
manifest_path = root / 'benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json'
manifest = json.loads(manifest_path.read_text())
cases = random.Random(13).sample(manifest['cases'], 8)
molecules = [(case['index'], chematic.from_smiles(case['smiles']).add_hydrogens()) for case in cases]
seeds = list(range(42, 50))

def run(batch):
    results = []
    start = time.perf_counter()
    for index, mol in molecules:
        if batch:
            coords = mol.etkdg_v4_aio_embed_seeds(seeds, max_iterations=5)
        else:
            coords = []
            for seed in seeds:
                try:
                    coords.append(mol.etkdg_v4_aio_embed(random_seed=seed, max_iterations=5))
                except RuntimeError as e:
                    if 'attempt limit exhausted' not in str(e):
                        raise
                    coords.append(None)
        results.append({'index': index, 'coordinates': coords})
    return time.perf_counter() - start, results

# Warm both paths, then alternate their order to reduce ordering bias.
warm_single, reference = run(False)
warm_batch, observed = run(True)
assert observed == reference
runs = []
for iteration in range(3):
    values = {}
    for batch in ([False, True] if iteration % 2 == 0 else [True, False]):
        elapsed, result = run(batch)
        assert result == reference
        values['batch' if batch else 'single'] = elapsed
    runs.append(values)
report = {'platform': platform.platform(), 'python': sys.version,
          'extension_sha256': hashlib.sha256(Path(extension.__file__).read_bytes()).hexdigest(),
          'manifest_sha256': hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
          'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          'sample_seed': 13, 'indices': [i for i, _ in molecules], 'seeds': seeds,
          'max_iterations': 5, 'warmup_seconds': {'single': warm_single, 'batch': warm_batch},
          'runs_seconds': runs, 'all_results_identical': True,
          'success_count': sum(p is not None for row in reference for p in row['coordinates']),
          'result_sha256': hashlib.sha256(json.dumps(reference, separators=(',', ':'), allow_nan=False).encode()).hexdigest(),
          'median_single_seconds': statistics.median(x['single'] for x in runs),
          'median_batch_seconds': statistics.median(x['batch'] for x in runs)}
Path(sys.argv[1]).write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
