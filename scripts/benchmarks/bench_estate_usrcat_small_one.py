"""Measure first calls for one small SMILES input and one descriptor."""

import hashlib
import json
import statistics
import sys
import time

import chematic

smiles, operation = sys.argv[1:]
samples = []
for _ in range(7):
    molecules = [chematic.from_smiles(smiles) for _ in range(240)]
    start = time.perf_counter_ns()
    values = [getattr(mol, operation)() for mol in molecules]
    samples.append((time.perf_counter_ns() - start) / len(molecules))
digest = hashlib.sha256(json.dumps(values, allow_nan=False).encode()).hexdigest()
print(json.dumps({"ns": statistics.median(samples), "sha256": digest}))
