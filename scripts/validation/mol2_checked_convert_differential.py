#!/usr/bin/env python3
"""Compare ordinary and checked MOL2 conversion read-back with RDKit.

For each SMILES row the script records:
- the ordinary `convert(smiles, "smi", "mol2")` text read back by RDKit;
- `convert_to_mol2_checked` output (format, method, reason), read back by
  RDKit with `MolFromMol2Block` or `MolFromMolBlock` as the format says.
A row is "exact" when RDKit's canonical isomeric SMILES of the read-back
equals RDKit's canonical isomeric SMILES of the input SMILES.
Each row runs in its own subprocess with a wall-clock timeout.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def worker(index, smiles):
    import chematic
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    source = Chem.MolFromSmiles(smiles)
    expected = Chem.MolToSmiles(source) if source is not None else None
    row = {'i': index, 'smiles': smiles, 'source': expected}

    def read(text, fmt):
        mol = Chem.MolFromMol2Block(text) if fmt == 'mol2' else Chem.MolFromMolBlock(text)
        return Chem.MolToSmiles(mol) if mol is not None else None

    try:
        plain = chematic.convert(smiles, 'smi', 'mol2')
        row['plain_rdkit'] = read(plain, 'mol2')
    except ValueError as error:
        row['plain_error'] = str(error)
        row['plain_rdkit'] = None
    row['plain_exact'] = expected is not None and row['plain_rdkit'] == expected
    try:
        result = chematic.convert_to_mol2_checked(smiles, 'smi', random_seed=42, max_seeds=2)
    except ValueError as error:
        row.update(result='error', error=str(error), checked_exact=False)
        return row
    if len(result['records']) != 1:
        row.update(result='record_count', checked_exact=False)
        return row
    rec = result['records'][0]
    row.update(result='returned' if rec['format'] else 'refused', format=rec['format'],
               method=rec['method'], reason=rec['reason'],
               plain_mol2_preserved=rec['plain_mol2_preserved'])
    row['checked_rdkit'] = read(rec['text'], rec['format']) if rec['format'] else None
    row['checked_exact'] = expected is not None and row['checked_rdkit'] == expected
    # In-process plain verdict agrees with RDKit's own read-back of plain MOL2.
    row['plain_verdict_agrees'] = rec['plain_mol2_preserved'] == row['plain_exact']
    return row


def main():
    import chematic
    from rdkit import rdBase
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('smiles_file', type=Path,
                        help='one SMILES per line (first token), or a JSON manifest with --manifest')
    parser.add_argument('--manifest', action='store_true',
                        help='read rows[].smiles from a fetch_ccd_stereo_set.py manifest')
    parser.add_argument('output', type=Path)
    parser.add_argument('--expected-sha256')
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--count', type=int)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--timeout', type=int, default=90)
    args = parser.parse_args()
    if args.expected_sha256 and sha(args.smiles_file) != args.expected_sha256:
        parser.error('unexpected input hash')
    if rdBase.rdkitVersion != '2026.09.3':
        parser.error('expected RDKit 2026.09.3')
    if args.manifest:
        lines = [row['smiles'] for row in json.loads(args.smiles_file.read_text())['rows']]
    else:
        lines = [line.split()[0] for line in args.smiles_file.read_text().splitlines() if line.strip()]
    end = None if args.count is None else args.start + args.count
    smiles = lines[args.start:end]
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

    def evaluate(item):
        index, source = item
        try:
            proc = subprocess.run([sys.executable, '-s', __file__, '--worker', str(index), source],
                                  capture_output=True, text=True, timeout=args.timeout,
                                  env=env, check=False)
            if proc.returncode:
                return {'i': index, 'smiles': source, 'result': 'worker_error',
                        'error': proc.stderr[-1000:], 'checked_exact': False, 'plain_exact': False}
            return json.loads(proc.stdout)
        except subprocess.TimeoutExpired:
            return {'i': index, 'smiles': source, 'result': 'timeout',
                    'checked_exact': False, 'plain_exact': False}

    rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for n, row in enumerate(pool.map(evaluate, enumerate(smiles, args.start))):
            rows.append(row)
            if (n + 1) % 100 == 0:
                print(f'{n + 1}/{len(smiles)}', file=sys.stderr, flush=True)
    returned = [r for r in rows if r.get('result') == 'returned']
    counts = {
        'rows': len(rows),
        'plain_mol2_rdkit_exact': sum(r['plain_exact'] for r in rows),
        'checked_returned': len(returned),
        'checked_rdkit_exact': sum(r['checked_exact'] for r in rows),
        'checked_returned_not_exact': sum(not r['checked_exact'] for r in returned),
        'mol2_adopted': sum(r['format'] == 'mol2' for r in returned),
        'methods': dict(Counter(r['method'] for r in returned)),
        'results': dict(Counter(r.get('result') for r in rows)),
        'plain_verdict_false_accept': sum(r.get('plain_mol2_preserved') is True and not r['plain_exact']
                                          for r in rows),
        'plain_verdict_false_reject': sum(r.get('plain_mol2_preserved') is False and r['plain_exact']
                                          for r in rows),
    }
    report = {'input_sha256': sha(args.smiles_file), 'script_sha256': sha(__file__),
              'start': args.start, 'count': len(rows),
              'chematic_version': chematic.__version__, 'rdkit_version': rdBase.rdkitVersion,
              'chematic_extension_sha256': sha(chematic.chematic.__file__),
              'platform': platform.platform(), 'python': sys.version, 'seed': 42, 'max_seeds': 2,
              'workers': args.workers, 'worker_timeout_seconds': args.timeout,
              'counts': counts, 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps(counts, sort_keys=True))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        print(json.dumps(worker(int(sys.argv[2]), sys.argv[3])))
    else:
        main()
