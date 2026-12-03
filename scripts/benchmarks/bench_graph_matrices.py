#!/usr/bin/env python3
"""Measure checked graph-matrix APIs on fixed inputs, in fresh processes."""
import argparse
import hashlib
import json
import pathlib
import statistics
import time

from chematic import rdkit_compat as C

ROOT = pathlib.Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser()
parser.add_argument('--case', required=True)
parser.add_argument('--cold', action='store_true')
parser.add_argument('--operation', required=True, choices=['adjacency', 'distance', 'weighted'])
args = parser.parse_args()
if args.case.startswith('chain'):
    source_smiles = ['C' * int(args.case[5:])]
    molecules = [C.MolFromSmiles(source_smiles[0])]
else:
    files = {'chembl': 'chembl_accuracy_corpus_4999.smi', 'nci': 'nci_first_5k_smiles_only.smi'}
    molecules = []
    source_smiles = []
    for smiles in (ROOT / 'scripts/fixtures' / files[args.case]).read_text().splitlines():
        try:
            m = C.MolFromSmiles(smiles)
            if m is not None and m.GetNumAtoms() >= 50:
                # Use only molecules accepted by all three checked operations.
                C.GetAdjacencyMatrix(m)
                C.GetDistanceMatrix(m, useBO=True)
                molecules.append(m)
                source_smiles.append(smiles)
        except (ValueError, TypeError):
            continue
        if len(molecules) == 31:
            break
    if len(molecules) != 31:
        raise RuntimeError('insufficient accepted molecules')
functions = {
    'adjacency': C.GetAdjacencyMatrix,
    'distance': C.GetDistanceMatrix,
    'weighted': lambda mol: C.GetDistanceMatrix(mol, useBO=True),
}
def run():
    return [functions[args.operation](m) for m in molecules]
if not args.cold:
    run()
samples = []
for _ in range(3):
    if args.cold:
        molecules = [C.MolFromSmiles(smiles) for smiles in source_smiles]
    start = time.perf_counter_ns()
    matrices = run()
    samples.append(time.perf_counter_ns() - start)
hash_obj = hashlib.sha256()
for matrix in matrices:
    hash_obj.update(matrix.tobytes())
print(json.dumps({'ns': statistics.median(samples), 'digest': hash_obj.hexdigest(), 'sizes': [m.GetNumAtoms() for m in molecules]}))
