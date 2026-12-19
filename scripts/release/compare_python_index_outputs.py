#!/usr/bin/env python3
"""Hash search outputs across separately installed Python distributions.

The first 1000 input lines form the index. Eight evenly spaced rows are queried
at four thresholds for each built-in fingerprint profile. Inspect package and
input provenance before comparing the hashes.
"""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import chematic


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    data = args.input.read_bytes()
    rows = data.decode("utf-8").splitlines()[:1000]
    if len(rows) < 1000:
        parser.error("input must contain at least 1000 SMILES")
    queries = rows[::137][:8]
    digest = hashlib.sha256()
    for profile in ("ecfp4", "ecfp6", "ecfp4_chiral", "fcfp4", "maccs", "topo_path", "rdkit_ecfp4"):
        index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp=profile)
        result = {"profile": profile, "count": len(index), "failed": index.failed_indices(), "queries": [
            index.search_threshold(query, threshold, k=1000)
            for query in queries for threshold in (0.3, 0.7, 0.9, 1.0)
        ]}
        digest.update(json.dumps(result, separators=(",", ":"), ensure_ascii=False).encode())
        digest.update(b"\n")
    print(json.dumps({"python": platform.python_version(), "package": chematic.__file__,
                      "input_sha256": hashlib.sha256(data).hexdigest(), "rows": len(rows),
                      "profiles": 7, "queries": len(queries), "thresholds": 4,
                      "output_sha256": digest.hexdigest()}))


if __name__ == "__main__":
    main()
