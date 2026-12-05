"""Run the opt-in continuation API on previously unfinished exposed cases."""
import argparse
import hashlib
import json
import os
import platform
import sys
from pathlib import Path

import chematic
import chematic.chematic as extension

PREPARED_SHA = '61045813b5e85fbf46a01cc68df4cc839e44f1482be4fef431dbe2cd347577f6'
BASELINE_SHA = '07afe7d6ea0805518bb973c399427a74fada09654d511c7d4bbe2895df9c9ad7'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared', type=Path, required=True)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--limit', type=int, default=0)
    args = parser.parse_args()
    if sha(args.prepared) != PREPARED_SHA or sha(args.baseline) != BASELINE_SHA or args.limit < 0:
        parser.error('input hash or limit mismatch')
    prepared = [json.loads(s) for s in args.prepared.read_text().splitlines()]
    baseline = [json.loads(s) for s in args.baseline.read_text().splitlines()]
    if len(prepared) != 139 or len(baseline) != 139:
        parser.error('expected 138 prior input records')
    selected = [(pre, old) for pre, old in zip(prepared[1:], baseline[1:])
                if 'report' in old and any(e['outcome'] == 'not_converged' for e in old['report']['entries'])]
    if len(selected) != 26 or any(a['member_sha256'] != b['member_sha256'] for a,b in selected):
        parser.error('unexpected unfinished-case selection')
    if args.limit:
        selected = selected[:args.limit]
    meta = {'kind': 'metadata', 'prepared_sha256': PREPARED_SHA, 'baseline_sha256': BASELINE_SHA,
            'script_sha256': sha(__file__), 'extension_sha256': sha(extension.__file__),
            'platform': platform.platform(), 'python': sys.version, 'rayon_num_threads': os.environ.get('RAYON_NUM_THREADS'),
            'selected': len(selected), 'limit': args.limit, 'initial_mmff_iterations': 500,
            'continuation_mmff_iterations': 500, 'seeds': [42, 43, 44, 45],
            'purpose': 'targeted exposed development only'}
    with args.output.open('w') as out:
        out.write(json.dumps(meta, allow_nan=False) + '\n')
        out.flush()
        for n,(pre, old) in enumerate(selected, 1):
            row = {'kind': 'row', 'member_sha256': pre['member_sha256']}
            try:
                mol = chematic.from_smiles(pre['smiles']).add_hydrogens()
                report = mol.etkdg_v4_aio_embed_seeds_mmff_continued(
                    [42,43,44,45], max_iterations=5, max_mmff_iters=500, continuation_mmff_iters=500)
                row['initial_equal_baseline'] = report['initial'] == old['report']
                row['report'] = report
            except Exception as error:
                row['error'] = type(error).__name__ + ': ' + str(error)
            out.write(json.dumps(row, allow_nan=False, separators=(',', ':')) + '\n')
            out.flush()
            if n % 5 == 0:
                print(n, '/', len(selected), flush=True)


if __name__ == '__main__':
    main()
