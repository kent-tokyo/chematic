"""Digest first-call E-State indices results for the fixed RDKit.js corpus."""

import hashlib
import json
import struct
from pathlib import Path

import chematic

corpus = Path(__file__).resolve().parents[2] / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
digest = hashlib.sha256()
parsed = 0
errors = 0
for line in corpus.read_text().splitlines():
    if not line.strip():
        continue
    try:
        mol = chematic.from_smiles(line.split()[0])
        values = mol.estate_indices()
        digest.update(b"V")
        digest.update(struct.pack("<I", len(values)))
        for value in values:
            digest.update(struct.pack("<d", value))
        parsed += 1
    except Exception as error:
        digest.update(b"E")
        digest.update(type(error).__name__.encode())
        digest.update(str(error).encode())
        errors += 1
print(json.dumps({"sha256": digest.hexdigest(), "parsed": parsed, "errors": errors}))
