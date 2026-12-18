#!/usr/bin/env python3
"""Measure bounded optimized ensembles on an exposed 128-molecule corpus."""
import argparse
from collections import Counter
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
    rows = json.loads((HERE / 'input.json').read_text())['rows']
    config = chematic.PipelineV2Config.safe(
        force_field='mmff94_with_uff_fallback', stereo_policy='verify_only',
        ring_torsion_policy='diagnostic_only', max_attempts=1,
        force_field_max_iterations=200,
    )
    ensemble = chematic.EnsembleV2Config(config, count=10, base_seed=42,
                                          rmsd_threshold=0.5)
    start = time.perf_counter()
    results = chematic.conformer_ensemble_smiles_batch_v2(
        [row['canonical_smiles'] for row in rows], ensemble, threads=threads)
    elapsed = time.perf_counter() - start
    if len(results) != len(rows):
        raise ValueError('batch result count differs from input')
    digest_rows, cases = [], []
    totals = Counter()
    for row, result in zip(rows, results):
        case = {'nci_id': row['nci_id']}
        if 'error' in result:
            case.update(status='error', stage=result.get('stage'), error=result['error'])
            totals['molecule_errors'] += 1
            digest_rows.append(case)
        else:
            data = result['result']
            attempts = []
            for attempt in data['attempts']:
                item = {'attempt_index': attempt['attempt_index'], 'seed': attempt['seed'],
                        'outcome': attempt['outcome']}
                if attempt['outcome'] == 'success':
                    success = attempt['success']
                    item['success'] = success
                    totals['successful_attempts'] += 1
                    totals['fallback_attempts'] += int(success['fallback_reason'] is not None)
                    totals['pruned_attempts'] += int(success['disposition']['kind'] == 'pruned_as_duplicate')
                else:
                    totals['failed_attempts'] += 1
                    item['failure_stage'] = attempt['failure']['stage']
                attempts.append(item)
            kept = len(data['conformers'])
            case.update(status='ok' if kept else 'no_conformers', kept=kept,
                        successful_attempts=sum(a['outcome'] == 'success' for a in attempts),
                        failed_attempts=sum(a['outcome'] == 'failure' for a in attempts))
            totals['molecules_with_conformers'] += int(kept > 0)
            totals['molecules_without_conformers'] += int(kept == 0)
            totals['kept_conformers'] += kept
            digest_rows.append({'nci_id': row['nci_id'], 'atom_symbols': result['atom_symbols'],
                                'conformers': data['conformers'], 'provenance': data['conformer_provenance'],
                                'termination': data['termination'], 'attempts': attempts})
        cases.append(case)
    digest = hashlib.sha256(json.dumps(digest_rows, sort_keys=True, separators=(',', ':'),
                                       allow_nan=False).encode()).hexdigest()
    print(json.dumps({'threads': threads, 'seconds': elapsed,
                      'peak_rss_raw': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      'counts': dict(totals), 'cases': cases, 'digest_sha256': digest}, allow_nan=False))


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
            proc = subprocess.run([sys.executable, __file__, '--worker', str(threads)],
                                  check=True, capture_output=True, text=True, env=env)
            runs.append(json.loads(proc.stdout))
    one = statistics.median(r['seconds'] for r in runs if r['threads'] == 1)
    eight = statistics.median(r['seconds'] for r in runs if r['threads'] == 8)
    print(json.dumps({'schema_version': 1, 'platform': platform.platform(),
          'logical_cpus': os.cpu_count(), 'python': sys.version, 'chematic_module': chematic.__file__,
          'source_revision': args.source_revision, 'wheel_sha256': args.wheel_sha256,
          'build_profile': args.build_profile,
          'input_sha256': hashlib.sha256((HERE / 'input.json').read_bytes()).hexdigest(),
          'rss_units': 'bytes on macOS; KiB on Linux', 'runs': runs,
          'median_seconds_1_thread': one, 'median_seconds_8_threads': eight,
          'median_speedup_8_over_1': one / eight,
          'all_digests_match': len({r['digest_sha256'] for r in runs}) == 1}, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
