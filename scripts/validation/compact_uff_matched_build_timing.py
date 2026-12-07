#!/usr/bin/env python3
"""Alternating, warmed local timings for same-profile compact-ensemble builds."""
import argparse
from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys

CASES = ['FP(F)(F)(F)F', 'C[PH](F)(Cl)Br', 'OB(O)c1ccccc1CCO', 'B(O)(O)CCCCCCCC']
WORKER = r'''import hashlib,json,sys,time
from pathlib import Path
import chematic
warm=chematic.from_smiles('B(O)(O)O').add_hydrogens()
warm.compact_conformer_ensemble(1,candidates=1,random_seed=42,max_iters=20)
m=chematic.from_smiles(sys.argv[1]).add_hydrogens()
t=time.perf_counter()
result=m.compact_conformer_ensemble(10,candidates=30,random_seed=42,rms_threshold=1.0,max_iters=200)
elapsed=time.perf_counter()-t
payload=json.dumps(result,sort_keys=True,separators=(',', ':'),allow_nan=False)
print(json.dumps({'seconds':elapsed,'result':result,'result_sha256':hashlib.sha256(payload.encode()).hexdigest(),
 'extension_sha256':hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest()}))'''

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline-dir', required=True, type=Path)
    parser.add_argument('--candidate-dir', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    dirs = {'baseline': args.baseline_dir, 'candidate': args.candidate_dir}
    rows = []
    for case in CASES:
        for trial in range(6):
            order = ('baseline', 'candidate') if trial % 2 == 0 else ('candidate', 'baseline')
            for arm in order:
                env = dict(os.environ, PYTHONPATH=str(dirs[arm]), RAYON_NUM_THREADS='1',
                           OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
                try:
                    p = subprocess.run([sys.executable, '-s', '-c', WORKER, case], env=env,
                                       capture_output=True, text=True, timeout=120)
                except subprocess.TimeoutExpired:
                    rows.append({'smiles': case, 'trial': trial, 'arm': arm, 'outcome': 'timeout'})
                    continue
                if p.returncode:
                    rows.append({'smiles': case, 'trial': trial, 'arm': arm, 'outcome': 'error',
                                 'error': p.stderr[-1000:]})
                    continue
                try:
                    data = json.loads(p.stdout)
                except json.JSONDecodeError:
                    rows.append({'smiles': case, 'trial': trial, 'arm': arm, 'outcome': 'invalid_output'})
                    continue
                rows.append({'smiles': case, 'trial': trial, 'arm': arm, 'outcome': 'ok', **data})
            print(case, trial, flush=True)
    summaries = []
    for case in CASES:
        by_arm = {arm: [r for r in rows if r['smiles'] == case and r['arm'] == arm] for arm in dirs}
        complete = all(len(rs) == 6 and all(r['outcome'] == 'ok' for r in rs) for rs in by_arm.values())
        if not complete:
            summaries.append({'smiles': case, 'complete': False})
            continue
        paired = all(by_arm['baseline'][i]['result_sha256'] == by_arm['candidate'][i]['result_sha256'] for i in range(6))
        summaries.append({'smiles': case, 'complete': True, 'force_field': by_arm['baseline'][0]['result']['force_field'],
                          'paired_outputs_identical': paired,
                          'baseline_median_s': statistics.median(r['seconds'] for r in by_arm['baseline']),
                          'candidate_median_s': statistics.median(r['seconds'] for r in by_arm['candidate'])})
    result = {'script_sha256': sha(__file__), 'python': sys.version, 'platform': platform.platform(),
              'threads': 1, 'repetitions': 6, 'candidates': 30, 'max_conformers': 10,
              'max_iters': 200, 'rms_threshold': 1.0, 'seed': 42, 'summaries': summaries, 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + '\n')
    print(json.dumps(summaries, sort_keys=True))

if __name__ == '__main__':
    main()
