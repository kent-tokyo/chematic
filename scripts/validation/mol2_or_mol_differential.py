#!/usr/bin/env python3
"""Compare checked MOL2-or-MOL output with independent RDKit and Open Babel."""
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


def worker(index, smiles, obabel):
    import chematic
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    try:
        text, format_id, reason = chematic.smiles_to_mol2_or_mol_checked(smiles, random_seed=42, max_seeds=2)
    except ValueError as error:
        return {'i': index, 'result': 'refused', 'error': str(error)}
    source = Chem.MolFromSmiles(smiles)
    if format_id == 'mol2':
        rdkit = Chem.MolFromMol2Block(text)
    elif format_id == 'mol':
        rdkit = Chem.MolFromMolBlock(text)
    else:
        return {'i': index, 'result': 'unknown_format', 'format': format_id}
    ob = subprocess.run([obabel, '-i' + format_id, '-ocan'], input=text, text=True,
                        capture_output=True, timeout=20, check=False)
    ob_mol = Chem.MolFromSmiles(ob.stdout.split()[0]) if ob.stdout.strip() else None
    before = Chem.MolToSmiles(source) if source is not None else None
    rdkit_smiles = Chem.MolToSmiles(rdkit) if rdkit is not None else None
    ob_smiles = Chem.MolToSmiles(ob_mol) if ob_mol is not None else None
    return {'i': index, 'result': 'returned', 'format': format_id, 'mol2_rejection': reason, 'source': before,
            'rdkit': rdkit_smiles, 'openbabel': ob_smiles, 'openbabel_exit': ob.returncode,
            'rdkit_exact': before is not None and before == rdkit_smiles,
            'openbabel_exact': before is not None and before == ob_smiles}


def main():
    import chematic
    from rdkit import rdBase
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('corpus', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--obabel', default='obabel')
    args = parser.parse_args()
    if sha(args.corpus) != CORPUS_SHA256:
        parser.error('unexpected corpus hash')
    if rdBase.rdkitVersion != '2026.09.3':
        parser.error('expected RDKit 2026.09.3')
    smiles = [line.split()[0] for line in args.corpus.read_text().splitlines()][:400]
    if len(smiles) != 400:
        parser.error('expected 400 rows')
    version = subprocess.run([args.obabel, '-V'], text=True, capture_output=True,
                             timeout=20, check=True).stdout.strip()
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

    def evaluate(item):
        index, source = item
        try:
            proc = subprocess.run([sys.executable, '-s', __file__, '--worker', str(index),
                                   source, args.obabel], capture_output=True, text=True,
                                  timeout=90, env=env, check=False)
            if proc.returncode:
                return {'i': index, 'result': 'worker_error', 'error': proc.stderr[-1000:]}
            return json.loads(proc.stdout)
        except subprocess.TimeoutExpired:
            return {'i': index, 'result': 'timeout'}
        except json.JSONDecodeError:
            return {'i': index, 'result': 'invalid_output'}

    rows = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for index, row in enumerate(pool.map(evaluate, enumerate(smiles))):
            rows.append(row)
            if (index + 1) % 50 == 0:
                print(f'{index + 1}/400', file=sys.stderr, flush=True)
    counts = Counter(row['result'] if row['result'] != 'returned' else
                     f"{row['format']}:rdkit={row['rdkit_exact']}:openbabel={row['openbabel_exact']}"
                     for row in rows)
    report = {'corpus_sha256': sha(args.corpus), 'script_sha256': sha(__file__),
              'chematic_version': chematic.__version__, 'rdkit_version': rdBase.rdkitVersion,
              'chematic_extension_sha256': sha(chematic.chematic.__file__),
              'rdkit_extension_sha256': sha(rdBase.__file__), 'openbabel_version': version,
              'platform': platform.platform(), 'python': sys.version, 'seed': 42,
              'max_seeds': 2, 'workers': 4, 'worker_timeout_seconds': 90,
              'openbabel_timeout_seconds': 20, 'counts': dict(counts), 'rows': rows}
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps(report['counts'], sort_keys=True))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        print(json.dumps(worker(int(sys.argv[2]), sys.argv[3], sys.argv[4])))
    else:
        main()
