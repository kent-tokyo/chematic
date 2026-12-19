#!/usr/bin/env python3
"""Compare serial and parallel batch execution on a fixed exposed corpus.

Install the intended release wheel in an isolated environment before running.
Each measurement is a fresh child; the digest deliberately excludes timing
diagnostics and includes every returned coordinate and per-input error.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import statistics
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent


def worker(threads):
    import chematic
    inputs = json.loads((HERE / 'input.json').read_text())['rows']
    smiles = [row['canonical_smiles'] for row in inputs]
    per = chematic.PipelineV2Config.safe(
        force_field='none', stereo_policy='verify_only',
        ring_torsion_policy='diagnostic_only', max_attempts=1,
    )
    config = chematic.EnsembleV2Config(per, count=10, base_seed=42, rmsd_threshold=0.0)
    start = time.perf_counter()
    results = chematic.conformer_ensemble_smiles_batch_v2(smiles, config, threads=threads)
    elapsed = time.perf_counter() - start
    assert len(results) == len(inputs)
    output = []
    for result in results:
        if 'error' in result:
            output.append({'stage': result.get('stage'), 'error': result['error']})
        else:
            data = result['result']
            output.append({'atom_symbols': result['atom_symbols'],
                           'conformers': data['conformers'],
                           'termination': data['termination']})
    encoded = json.dumps(output, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    print(json.dumps({'threads': threads, 'seconds': elapsed,
                      'peak_rss_raw': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      'input_count': len(inputs),
                      'success_with_conformers': sum(bool(r.get('conformers')) for r in output),
                      'digest_sha256': hashlib.sha256(encoded).hexdigest()}))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--worker', type=int, choices=(1, 8))
    parser.add_argument('--rounds', type=int, default=3)
    parser.add_argument('--source-revision', default='unspecified')
    parser.add_argument('--wheel-sha256', default='unspecified')
    parser.add_argument('--build-profile', default='unspecified')
    args = parser.parse_args()
    if args.worker:
        worker(args.worker)
        return
    if args.rounds < 1:
        parser.error('--rounds must be positive')
    import chematic
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    runs = []
    for i in range(args.rounds):
        for threads in ((1, 8) if i % 2 == 0 else (8, 1)):
            completed = subprocess.run([sys.executable, __file__, '--worker', str(threads)],
                                       check=True, capture_output=True, text=True, env=env)
            runs.append(json.loads(completed.stdout))
    one = statistics.median(r['seconds'] for r in runs if r['threads'] == 1)
    eight = statistics.median(r['seconds'] for r in runs if r['threads'] == 8)
    result = {'schema_version': 1, 'platform': platform.platform(),
              'processor': platform.processor(), 'logical_cpus': os.cpu_count(),
              'python': sys.version, 'chematic_module': chematic.__file__,
              'source_revision': args.source_revision, 'wheel_sha256': args.wheel_sha256,
              'build_profile': args.build_profile,
              'input_sha256': hashlib.sha256((HERE / 'input.json').read_bytes()).hexdigest(),
              'rss_units': 'bytes on macOS; KiB on Linux',
              'scope': '10 unoptimized embedding attempts per input; no RMSD pruning; explicit hydrogens',
              'runs': runs, 'median_seconds_1_thread': one,
              'median_seconds_8_threads': eight, 'median_speedup_8_over_1': one / eight,
              'all_coordinate_digests_match': len({r['digest_sha256'] for r in runs}) == 1}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
