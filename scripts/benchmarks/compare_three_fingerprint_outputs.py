#!/usr/bin/env python3
"""Print a digest of outputs on one complete corpus and edge inputs."""
import hashlib
import json
import sys
from pathlib import Path

import chematic

rows = Path(sys.argv[1]).read_text().splitlines()
rows += [
    "[Na+].[Cl-]",
    "[13CH3:7][C@H](F)Cl",
    "C1CCCCC1",
    "[NH4+].[O-]C=O",
    "*",
    "C=C/C=C\\C",
    "[H][C@](F)(Cl)Br",
    "",
]
digest = hashlib.sha256()
errors = 0
for row in rows:
    try:
        molecule = chematic.from_smiles(row)
        result = [molecule.pharmacophore_fp().hex(), molecule.bertz_ct]
        for radius, count, seed in [(0, 0, 0), (0, 1, 9), (1, 64, 13), (2, 128, 0), (3, 16, 2)]:
            result.append(molecule.mhfp_config(radius=radius, num_hashes=count, seed=seed))
        encoded = json.dumps(result, separators=(",", ":"), allow_nan=True).encode()
    except Exception as error:
        errors += 1
        encoded = json.dumps([type(error).__name__, str(error)]).encode()
    digest.update(len(encoded).to_bytes(8, "little"))
    digest.update(encoded)
print(len(rows), errors, digest.hexdigest())
