#!/usr/bin/env python3
"""Time two local CPython wheels on the same fixed 36-molecule v4 sample."""
import argparse
import gzip
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import time
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'benchmarks/2026-12-05-near-linear-inversion/original.json.gz'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def worker(wheel):
    import chematic
    import chematic.chematic as native
    with zipfile.ZipFile(wheel) as z:
        names = [n for n in z.namelist() if n.startswith('chematic/chematic.') and n.endswith('.so')]
        if len(names) != 1 or hashlib.sha256(z.read(names[0])).hexdigest() != sha(native.__file__):
            raise ValueError('loaded extension differs from wheel')
    with gzip.open(SOURCE, 'rt') as f:
        source = json.load(f)
    sample = []
    for row in source['rows']:
        if 'chematic_error' in row:
            continue
        mol = chematic.from_smiles(row['smiles']).add_hydrogens()
        if len(mol.atom_table) <= 60:
            sample.append((row['index'], mol))
        if len(sample) == 36:
            break
    if len(sample) != 36:
        raise ValueError('insufficient inputs')
    def run():
        started = time.perf_counter()
        for _, mol in sample:
            coords = mol.etkdg_embed_corrected(random_seed=42, et_version=4)
            if len(coords) != mol.atom_count:
                raise ValueError('invalid coordinate count')
        return time.perf_counter() - started
    run()
    print(json.dumps({'seconds': run(), 'indices': [i for i, _ in sample],
                      'wheel_sha256': sha(wheel), 'extension_sha256': sha(native.__file__)}))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--worker', type=Path)
    p.add_argument('--baseline-wheel', type=Path)
    p.add_argument('--baseline-site', type=Path)
    p.add_argument('--candidate-wheel', type=Path)
    p.add_argument('--candidate-site', type=Path)
    p.add_argument('--output', type=Path)
    a = p.parse_args()
    if a.worker:
        worker(a.worker)
        return
    if any(x is None for x in (a.baseline_wheel, a.baseline_site, a.candidate_wheel, a.candidate_site, a.output)):
        p.error('both wheels, extracted sites and output are required')
    arms = {'baseline': (a.baseline_wheel, a.baseline_site), 'candidate': (a.candidate_wheel, a.candidate_site)}
    rounds = []
    for i in range(5):
        result = {}
        for name in (('baseline', 'candidate') if i % 2 == 0 else ('candidate', 'baseline')):
            wheel, site = arms[name]
            env = {**os.environ, 'PYTHONPATH': os.pathsep.join((str(site), os.environ.get('PYTHONPATH', ''))), 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'}
            value = subprocess.check_output([sys.executable, __file__, '--worker', str(wheel)], env=env, text=True)
            result[name] = json.loads(value)
        if result['baseline']['indices'] != result['candidate']['indices']:
            raise ValueError('input mismatch')
        rounds.append(result)
    out = {'platform': platform.platform(), 'python': sys.version, 'source_sha256': sha(SOURCE),
           'script_sha256': sha(__file__), 'rounds': rounds,
           'median_seconds': {name: statistics.median(r[name]['seconds'] for r in rounds) for name in arms}}
    a.output.write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
    print(out['median_seconds'])


if __name__ == '__main__':
    main()
