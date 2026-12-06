#!/usr/bin/env python3
"""Probe a second seed for the 132 exposed checked-MOL2 identity refusals."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase

CORPUS_HASH = 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'
WORKER = '''import chematic, json, sys
try:
    text = chematic.smiles_to_mol2_3d_checked(sys.argv[1], random_seed=84, max_seeds=1)
    print(json.dumps({'text': text}))
except Exception as error:
    print(json.dumps({'error': str(error)}))
'''

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('corpus', type=Path)
    parser.add_argument('prior', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if sha(args.corpus) != CORPUS_HASH:
        parser.error('unexpected corpus hash')
    prior = json.loads(args.prior.read_text())
    if prior.get('corpus_sha256') != CORPUS_HASH or prior.get('seed') != 42:
        parser.error('unexpected prior corpus or seed')
    indices = [r['i'] for r in prior['rows'] if r['result'] == 'identity_mismatch']
    if len(indices) != 132 or len(set(indices)) != 132:
        parser.error('expected 132 distinct prior identity refusals')
    corpus = args.corpus.read_text().splitlines()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    for index in indices:
        source = corpus[index]
        try:
            process = subprocess.run([sys.executable, '-s', '-c', WORKER, source],
                                     capture_output=True, text=True, timeout=30, env=env)
        except subprocess.TimeoutExpired:
            rows.append({'index': index, 'outcome': 'timeout'})
            continue
        if process.returncode != 0:
            rows.append({'index': index, 'outcome': 'worker_error', 'error': process.stderr[-500:]})
            continue
        try:
            result = json.loads(process.stdout)
        except json.JSONDecodeError:
            rows.append({'index': index, 'outcome': 'invalid_output'})
            continue
        if 'error' in result:
            rows.append({'index': index, 'outcome': 'refused', 'error': result['error']})
            continue
        before = Chem.MolFromSmiles(source)
        after = Chem.MolFromMol2Block(result['text'])
        equal = before is not None and after is not None and Chem.MolToSmiles(before) == Chem.MolToSmiles(after)
        rows.append({'index': index, 'outcome': 'returned_exact' if equal else 'returned_nonexact'})
    output = {'corpus_sha256': CORPUS_HASH, 'prior_sha256': sha(args.prior),
              'script_sha256': sha(__file__), 'seed': 84, 'max_seeds': 1, 'timeout_s': 30,
              'chematic_version': chematic.__version__, 'rdkit_version': rdBase.rdkitVersion,
              'chematic_extension_sha256': sha(chematic.chematic.__file__),
              'rdkit_extension_sha256': sha(rdBase.__file__), 'python': sys.version,
              'platform': platform.platform(), 'counts': dict(Counter(r['outcome'] for r in rows)),
              'rows': rows}
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps(output['counts'], sort_keys=True))

if __name__ == '__main__':
    main()
