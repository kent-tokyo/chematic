#!/usr/bin/env python3
"""Hash checked outputs and exception types for a fixed SMILES corpus."""
import hashlib
import json
import sys
from pathlib import Path
from chematic import rdkit_compat as C

root = Path(__file__).resolve().parents[2]
files = ['chembl_accuracy_corpus_4999.smi', 'nci_first_5k_smiles_only.smi']
digests = {}
for name in files:
    digest = hashlib.sha256()
    counts = {'matrices': 0, 'errors': 0}
    rows = (root / 'scripts/fixtures' / name).read_text().splitlines()[:1000]
    for smiles in rows:
        try:
            mol = C.MolFromSmiles(smiles)
            for operation in (lambda: C.GetAdjacencyMatrix(mol), lambda: C.GetAdjacencyMatrix(mol, useBO=True), lambda: C.GetDistanceMatrix(mol), lambda: C.GetDistanceMatrix(mol, useBO=True), lambda: C.GetDistanceMatrix(mol, useBO=True, useAtomWts=True)):
                try:
                    matrix = operation()
                    counts['matrices'] += 1
                    digest.update(str((matrix.shape, str(matrix.dtype))).encode())
                    digest.update(matrix.tobytes())
                except Exception as error:
                    counts['errors'] += 1
                    digest.update((type(error).__name__ + ':' + str(error)).encode())
        except Exception as error:
            counts['errors'] += 1
            digest.update((type(error).__name__ + ':' + str(error)).encode())
    digests[name] = {'sha256': digest.hexdigest(), **counts}
    if counts['matrices'] < 1000:
        raise RuntimeError('insufficient accepted outputs')
json.dump(digests, sys.stdout, sort_keys=True)
