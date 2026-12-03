"""Measure first descriptor calls on pre-parsed molecules."""
import json
from pathlib import Path
import statistics
import sys
import time

import chematic

root = Path(__file__).resolve().parents[1] / 'fixtures'
name, operation = sys.argv[1:]
if name == 'chain8':
    smiles = ['C' * 8] * 31
else:
    filenames = {'chembl': 'chembl_accuracy_corpus_4999.smi', 'nci': 'nci_first_5k_smiles_only.smi'}
    smiles = []
    for line in (root / filenames[name]).read_text().splitlines():
        try:
            mol = chematic.from_smiles(line.strip())
            if mol.heavy_atoms >= 50:
                smiles.append(line.strip())
        except ValueError:
            continue
        if len(smiles) == 31:
            break
assert len(smiles) == 31
samples = []
for _ in range(7):
    molecules = [chematic.from_smiles(s) for s in smiles * 8]
    start = time.perf_counter_ns()
    values = []
    for mol in molecules:
        value = getattr(mol, operation)
        values.append(value() if callable(value) else value)
    samples.append((time.perf_counter_ns() - start) / len(molecules))
print(json.dumps({'ns': statistics.median(samples), 'values': values[:31]}))
