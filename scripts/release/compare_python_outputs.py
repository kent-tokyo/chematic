#!/usr/bin/env python3
"""Hash selected outputs for comparing two separately installed wheels.

Run this script in each Python environment against the same SMILES file. Check
both the package path and input hash before comparing output hashes. Exceptions
are included as their type and message; this is not a complete API comparison.
"""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import chematic


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="UTF-8 file containing one SMILES per line")
    args = parser.parse_args()
    data = args.input.read_bytes()
    digest = hashlib.sha256()
    success = errors = 0
    for line in data.decode("utf-8").splitlines():
        try:
            molecule = chematic.from_smiles(line.strip())
            result = [molecule.smiles, molecule.rdkit_smiles, molecule.rdkit_tpsa]
            success += 1
        except Exception as error:
            result = [type(error).__name__, str(error)]
            errors += 1
        digest.update(json.dumps(result, ensure_ascii=False, separators=(",", ":")).encode("utf-8"))
        digest.update(b"\n")
    print(json.dumps({
        "python": platform.python_version(),
        "package": chematic.__file__,
        "input_sha256": hashlib.sha256(data).hexdigest(),
        "rows": success + errors,
        "success": success,
        "errors": errors,
        "output_sha256": digest.hexdigest(),
    }))


if __name__ == "__main__":
    main()
