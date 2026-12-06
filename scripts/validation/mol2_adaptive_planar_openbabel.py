#!/usr/bin/env python3
"""Read the adaptive converter's exposed planar outputs with Open Babel."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('corpus', type=Path)
    parser.add_argument('selection', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--obabel', default='obabel')
    args = parser.parse_args()
    prior = json.loads(args.selection.read_text())
    if prior['corpus_sha256'] != sha(args.corpus):
        parser.error('corpus hash mismatch')
    if prior['chematic_extension_sha256'] != sha(chematic.chematic.__file__):
        parser.error('different chematic extension from selection')
    selected = [r['i'] for r in prior['rows'] if r['result'] == 'exact' and r['planar']]
    if len(selected) != len(set(selected)) or len(selected) != 307:
        parser.error('expected 307 unique planar outputs')
    smiles = [line.split()[0] for line in args.corpus.read_text().splitlines()]
    RDLogger.DisableLog('rdApp.*')
    version = subprocess.run([args.obabel, '-V'], capture_output=True, text=True, check=True).stdout.strip()

    def evaluate(index):
        source = smiles[index]
        try:
            text, planar = chematic.smiles_to_mol2_rdkit_checked(source, random_seed=42, max_seeds=2)
            if not planar:
                return {'i': index, 'result': 'selection_changed'}
            proc = subprocess.run([args.obabel, '-imol2', '-ocan'], input=text, text=True,
                                  capture_output=True, timeout=20, check=False)
            if proc.returncode or not proc.stdout.strip():
                return {'i': index, 'result': 'openbabel_error', 'exit': proc.returncode}
            converted = Chem.MolFromSmiles(proc.stdout.split()[0])
            expected_mol = Chem.MolFromSmiles(source)
            if converted is None or expected_mol is None:
                return {'i': index, 'result': 'parse_error'}
            expected, actual = Chem.MolToSmiles(expected_mol), Chem.MolToSmiles(converted)
            return {'i': index, 'result': 'exact' if expected == actual else 'different',
                    'expected': expected, 'actual': actual,
                    'actual_matches_source_chiral': converted.HasSubstructMatch(expected_mol, useChirality=True),
                    'source_matches_actual_chiral': expected_mol.HasSubstructMatch(converted, useChirality=True)}
        except subprocess.TimeoutExpired:
            return {'i': index, 'result': 'timeout'}
        except Exception as error:
            return {'i': index, 'result': 'error', 'error': str(error)}

    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(evaluate, selected))
    report = {'selection_sha256': sha(args.selection), 'corpus_sha256': sha(args.corpus),
              'script_sha256': sha(__file__), 'extension_sha256': sha(chematic.chematic.__file__),
              'rdkit_extension_sha256': sha(rdBase.__file__), 'rdkit': rdBase.rdkitVersion,
              'openbabel': version, 'platform': platform.platform(), 'python': sys.version,
              'workers': 4, 'timeout_seconds': 20, 'counts': dict(Counter(r['result'] for r in rows)),
              'rows': rows}
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps(report['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
