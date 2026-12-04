"""Measure first calls on a fixed mixed set of small molecules."""

import hashlib
import json
import statistics
import sys
import time

import chematic

SMILES = [
    "C", "CC", "CCO", "C1CCCCC1", "c1ccccc1", "N", "COC", "CC(=O)O",
    "C1=CC=CC=C1", "C.C", "CC(C)O", "C#N",
]
operation = sys.argv[1]
samples = []
for _ in range(7):
    molecules = [chematic.from_smiles(smiles) for smiles in SMILES * 20]
    start = time.perf_counter_ns()
    values = [getattr(mol, operation)() for mol in molecules]
    samples.append((time.perf_counter_ns() - start) / len(molecules))
digest = hashlib.sha256(json.dumps(values, allow_nan=False).encode()).hexdigest()
print(json.dumps({"ns": statistics.median(samples), "sha256": digest}))
