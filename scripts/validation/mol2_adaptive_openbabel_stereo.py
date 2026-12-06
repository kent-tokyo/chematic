#!/usr/bin/env python3
"""Check a targeted, exposed set of MOL2 stereo discrepancies with two readers."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

from rdkit import Chem, RDLogger, rdBase


def worker(index, smiles, obabel):
    import chematic
    expected_mol = Chem.MolFromSmiles(smiles)
    if expected_mol is None:
        raise ValueError('invalid fixture SMILES')
    try:
        text, planar = chematic.smiles_to_mol2_rdkit_checked(smiles, random_seed=42, max_seeds=2)
    except ValueError as error:
        return {'index': index, 'outcome': 'rejected', 'error': str(error)}
    rdkit = Chem.MolFromMol2Block(text)
    process = subprocess.run([obabel, '-imol2', '-ocan'], input=text, text=True,
                             capture_output=True, timeout=20, check=False)
    babel_smiles = process.stdout.split()[0] if process.stdout.strip() else None
    babel_mol = Chem.MolFromSmiles(babel_smiles) if babel_smiles else None
    expected = Chem.MolToSmiles(expected_mol)
    rdkit_smiles = Chem.MolToSmiles(rdkit) if rdkit is not None else None
    babel_canonical = Chem.MolToSmiles(babel_mol) if babel_mol is not None else None
    return {'index': index, 'outcome': 'returned', 'planar': planar, 'expected': expected,
            'rdkit': rdkit_smiles, 'openbabel_rdkit_canonical': babel_canonical,
            'rdkit_exact': rdkit_smiles == expected, 'openbabel_exact': babel_canonical == expected,
            'openbabel_exit': process.returncode}


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        RDLogger.DisableLog('rdApp.*')
        print(json.dumps(worker(int(sys.argv[2]), sys.argv[3], sys.argv[4])))
        return
    import chematic
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--obabel', default='obabel')
    parser.add_argument('--timeout', type=float, default=45)
    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error('timeout must be positive')
    RDLogger.DisableLog('rdApp.*')
    raw = args.fixture.read_bytes()
    fixture = json.loads(raw)
    if fixture['rdkit'] != rdBase.rdkitVersion or len(fixture['rows']) != 19:
        parser.error('unexpected comparator version or fixture size')
    version = subprocess.run([args.obabel, '-V'], text=True, capture_output=True,
                             timeout=20, check=False)
    rows, counts = [], Counter()
    seen = set()
    for case in fixture['rows']:
        index = case['index']
        if index in seen:
            parser.error('duplicate fixture index')
        seen.add(index)
        src = Chem.MolFromSmiles(case['input'])
        old = Chem.MolFromSmiles(case['baseline_openbabel'])
        if src is None or old is None or not old.HasSubstructMatch(src, useChirality=False) \
                or old.HasSubstructMatch(src, useChirality=True):
            parser.error(f'fixture no longer matches stereo selection: {index}')
        try:
            process = subprocess.run([sys.executable, '-s', __file__, '--worker',
                                      str(index), case['input'], args.obabel],
                                     text=True, capture_output=True, timeout=args.timeout, check=False)
        except subprocess.TimeoutExpired:
            row = {'index': index, 'outcome': 'timeout'}
        else:
            row = (json.loads(process.stdout) if process.returncode == 0 else
                   {'index': index, 'outcome': 'worker_error', 'error': process.stderr[-1000:]})
        rows.append(row)
        counts[row['outcome']] += 1
        if row['outcome'] == 'returned':
            counts['rdkit_exact'] += row['rdkit_exact']
            counts['openbabel_exact'] += row['openbabel_exact']
            counts['openbabel_nonzero_exit'] += row['openbabel_exit'] != 0
        print(index, row['outcome'], file=sys.stderr, flush=True)
    result = {'fixture_sha256': hashlib.sha256(raw).hexdigest(), 'rdkit': rdBase.rdkitVersion,
              'python': sys.version, 'platform': platform.platform(),
              'extension_sha256': hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'openbabel_version': version.stdout.strip(), 'timeout_seconds': args.timeout,
              'seed': 42, 'max_seeds': 2, 'counts': dict(counts), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result['counts'], sort_keys=True))
    if counts['timeout'] or counts['worker_error'] or counts['openbabel_nonzero_exit'] \
            or counts['returned'] != counts['rdkit_exact'] \
            or counts['returned'] != counts['openbabel_exact']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
