#!/usr/bin/env python3
"""Compare adaptive checked MOL2 conversion with independent RDKit read-back."""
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

CORPUS_SHA256 = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def worker(index, smiles):
    import chematic
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    try:
        text, planar = chematic.smiles_to_mol2_rdkit_checked(smiles, random_seed=42, max_seeds=2)
    except ValueError as error:
        return {'i': index, 'result': 'refused', 'error': str(error)}
    source, output = Chem.MolFromSmiles(smiles), Chem.MolFromMol2Block(text)
    if source is None or output is None:
        return {'i': index, 'result': 'rdkit_parse_failed', 'planar': planar}
    expected, actual = Chem.MolToSmiles(source), Chem.MolToSmiles(output)
    return {'i': index, 'result': 'exact' if expected == actual else 'different',
            'planar': planar, 'expected': expected, 'actual': actual}


def main():
    import chematic
    from rdkit import rdBase
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('corpus', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if sha(args.corpus) != CORPUS_SHA256:
        parser.error('unexpected corpus hash')
    smiles = [line.split()[0] for line in args.corpus.read_text().splitlines()][:400]
    if len(smiles) != 400:
        parser.error('expected at least 400 rows')
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    def evaluate(item):
        index, source = item
        try:
            proc = subprocess.run([sys.executable, '-s', __file__, '--worker', str(index), source],
                                  capture_output=True, text=True, timeout=60, env=env)
            if proc.returncode:
                row = {'i': index, 'result': 'worker_error', 'error': proc.stderr[-1000:]}
            else:
                row = json.loads(proc.stdout)
        except subprocess.TimeoutExpired:
            row = {'i': index, 'result': 'timeout'}
        return row
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = []
        for index, row in enumerate(pool.map(evaluate, enumerate(smiles))):
            rows.append(row)
            if (index + 1) % 50 == 0:
                print(f'{index + 1}/400', file=sys.stderr, flush=True)
    counts = Counter((r['result'] + ('_planar' if r.get('planar') else '_3d')
                      if r['result'] in ('exact', 'different', 'rdkit_parse_failed') else r['result'])
                     for r in rows)
    report = {'corpus_sha256': sha(args.corpus), 'script_sha256': sha(__file__),
              'chematic_extension_sha256': sha(chematic.chematic.__file__),
              'rdkit_extension_sha256': sha(rdBase.__file__), 'chematic_version': chematic.__version__,
              'rdkit_version': rdBase.rdkitVersion, 'python': sys.version,
              'platform': platform.platform(), 'seed': 42, 'max_seeds': 2,
              'timeout_seconds': 60, 'workers': 4, 'counts': dict(counts), 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps(report['counts'], sort_keys=True))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        print(json.dumps(worker(int(sys.argv[2]), sys.argv[3])))
    else:
        main()
