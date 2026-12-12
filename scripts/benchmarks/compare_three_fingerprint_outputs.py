#!/usr/bin/env python3
"""Print a digest of outputs on one complete corpus and edge inputs."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

import chematic

EDGE_INPUTS = [
    "[Na+].[Cl-]",
    "[13CH3:7][C@H](F)Cl",
    "C1CCCCC1",
    "[NH4+].[O-]C=O",
    "*",
    "C=C/C=C\\C",
    "[H][C@](F)(Cl)Br",
    "",
]


def corpus_rows(lines):
    """Remove line endings without loading the complete corpus."""
    for line in lines:
        yield line[:-1] if line.endswith("\n") else line


def main(path):
    digest = hashlib.sha256()
    errors = 0
    count = 0
    with Path(path).open(encoding="utf-8", newline=None) as source:
        for row in itertools.chain(corpus_rows(source), EDGE_INPUTS):
            count += 1
            try:
                molecule = chematic.from_smiles(row)
                result = [molecule.pharmacophore_fp().hex(), molecule.bertz_ct]
                for radius, num_hashes, seed in [(0, 0, 0), (0, 1, 9), (1, 64, 13), (2, 128, 0), (3, 16, 2)]:
                    result.append(molecule.mhfp_config(radius=radius, num_hashes=num_hashes, seed=seed))
                encoded = json.dumps(result, separators=(",", ":"), allow_nan=True).encode()
            except Exception as error:
                errors += 1
                encoded = json.dumps([type(error).__name__, str(error)]).encode()
            digest.update(len(encoded).to_bytes(8, "little"))
            digest.update(encoded)
    print(count, errors, digest.hexdigest())


if __name__ == "__main__":
    main(sys.argv[1])
