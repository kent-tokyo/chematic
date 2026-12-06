#!/usr/bin/env python3
"""Compare checked 3D MOL2 output against RDKit on a bounded exposed corpus.

Each row is isolated in a subprocess with a wall timeout. A result labelled
`different` is a reader discrepancy, not necessarily a chemical error.
"""
import argparse
from collections import Counter
import hashlib
import json
import subprocess
import sys
from pathlib import Path


def worker(index, smiles, seed, max_seeds):
    import chematic
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    try:
        text = chematic.smiles_to_mol2_3d_checked(smiles, random_seed=seed, max_seeds=max_seeds)
    except ValueError as exc:
        error = str(exc)
        kind = ('identity_mismatch' if 'identity differs' in error else
                'readback_rejected' if 'read-back' in error else 'embedding_or_input_rejected')
        return {'i': index, 'result': kind, 'error': error}
    before, after = Chem.MolFromSmiles(smiles), Chem.MolFromMol2Block(text)
    if before is None or after is None:
        return {'i': index, 'result': 'rdkit_parse_failed'}
    expected, actual = Chem.MolToSmiles(before), Chem.MolToSmiles(after)
    return {'i': index, 'result': 'exact' if expected == actual else 'different',
            'expected': expected, 'actual': actual}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('corpus')
    ap.add_argument('output')
    ap.add_argument('--count', type=int, default=400)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--max-seeds', type=int, default=2)
    ap.add_argument('--timeout', type=float, default=60)
    args = ap.parse_args()
    if args.count <= 0 or args.timeout <= 0:
        ap.error('count and timeout must be positive')
    source = Path(args.corpus).read_bytes()
    if hashlib.sha256(source).hexdigest() != 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f':
        raise ValueError('unexpected corpus hash')
    smiles = [line.split()[0] for line in source.decode().splitlines() if line.strip()][:args.count]
    if len(smiles) != args.count:
        raise ValueError('corpus is shorter than requested')
    rows, counts = [], Counter()
    for i, s in enumerate(smiles):
        try:
            proc = subprocess.run([sys.executable, '-s', __file__, '--worker', str(i), s,
                                   str(args.seed), str(args.max_seeds)], text=True, capture_output=True,
                                  timeout=args.timeout)
        except subprocess.TimeoutExpired:
            row = {'i': i, 'result': 'timeout'}
        else:
            if proc.returncode:
                row = {'i': i, 'result': 'worker_error', 'error': proc.stderr[-1000:]}
            else:
                row = json.loads(proc.stdout)
        counts[row['result']] += 1
        rows.append(row)
        if (i + 1) % 20 == 0:
            print(f'{i + 1}/{len(smiles)} {dict(counts)}', file=sys.stderr, flush=True)
    report = {'corpus_sha256': hashlib.sha256(source).hexdigest(), 'seed': args.seed,
              'max_seeds': args.max_seeds, 'timeout_seconds': args.timeout,
              'counts': dict(counts), 'rows': rows}
    Path(args.output).write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
    print(json.dumps(report['counts'], indent=2))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        print(json.dumps(worker(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))))
    else:
        main()
