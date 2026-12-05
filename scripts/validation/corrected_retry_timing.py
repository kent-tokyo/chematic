#!/usr/bin/env python3
"""Measure bounded retry overhead on a fixed small set and one recovery case."""
import argparse
import gzip
import hashlib
import json
import platform
import statistics
import sys
import time
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as native

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'benchmarks/2026-12-05-near-linear-inversion/original.json.gz'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--candidate-wheel', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    with zipfile.ZipFile(args.candidate_wheel) as wheel:
        names = [n for n in wheel.namelist() if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or hashlib.sha256(wheel.read(names[0])).hexdigest() != sha(native.__file__):
            raise ValueError('loaded extension differs from candidate wheel')
    with gzip.open(SOURCE, 'rt') as f:
        source = json.load(f)
    selected = []
    peptide = None
    for row in source['rows']:
        if row['index'] == 275:
            peptide = chematic.from_smiles(row['smiles']).add_hydrogens()
        if len(selected) == 36 or 'chematic_error' in row:
            continue
        mol = chematic.from_smiles(row['smiles']).add_hydrogens()
        if len(mol.atom_table) <= 60:
            selected.append((row['index'], row['smiles'], mol))
    if len(selected) != 36 or peptide is None:
        raise ValueError('insufficient inputs')

    def run(use_retry):
        start = time.perf_counter()
        for index, _, mol in selected:
            if use_retry:
                result = mol.etkdg_embed_corrected_retry(random_seed=42, et_version=4, max_seeds=2)
                if result is None or result['seed'] != 42 or result['attempts'] != 1:
                    raise ValueError(f'not a first-seed success: {index}')
            else:
                mol.etkdg_embed_corrected(random_seed=42, et_version=4)
        return time.perf_counter() - start

    run(False)
    run(True)
    rounds = []
    for i in range(5):
        times = {}
        for name in (('single', 'retry') if i % 2 == 0 else ('retry', 'single')):
            times[name] = run(name == 'retry')
        rounds.append(times)
    recovered = []
    for _ in range(5):
        start = time.perf_counter()
        result = peptide.etkdg_embed_corrected_retry(random_seed=42, et_version=4, max_seeds=2)
        elapsed = time.perf_counter() - start
        if result is None or result['seed'] != 84 or result['attempts'] != 2:
            raise ValueError('peptide did not recover at seed 84')
        recovered.append(elapsed)
    out = {'platform': platform.platform(), 'python': sys.version, 'candidate_wheel_sha256': sha(args.candidate_wheel),
           'extension_sha256': sha(native.__file__), 'source_sha256': sha(SOURCE), 'script_sha256': sha(__file__),
           'samples': [{'index': i, 'smiles': s, 'atoms': len(m.atom_table)} for i, s, m in selected],
           'rounds_seconds': rounds, 'median_single_seconds': statistics.median(r['single'] for r in rounds),
           'median_retry_seconds': statistics.median(r['retry'] for r in rounds),
           'peptide_recovery_seconds': recovered, 'peptide_recovery_median_seconds': statistics.median(recovered)}
    args.output.write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
    print('median single', out['median_single_seconds'], 'retry', out['median_retry_seconds'],
          'peptide recovery', out['peptide_recovery_median_seconds'])


if __name__ == '__main__':
    main()
