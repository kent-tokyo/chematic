#!/usr/bin/env python3
"""Regenerate the RDKit bounds-matrix boundary fixture.

Reads the molecule and flag rows of an existing fixture and recomputes every
bounds matrix with the installed RDKit:
``rdDistGeom.GetMoleculeBoundsMatrix(mol, set15bounds, scaleVDW=False,
doTriangleSmoothing, useMacrocycle14config)``. Rows with ``add_hs`` use
``Chem.AddHs``. The output records ``rdBase.rdkitVersion``.

Example::

    python3 scripts/generators/gen_rdkit_bounds_boundary.py \\
        validation/rdkit-2026.09.1-bounds-boundary.json \\
        validation/rdkit-2026.09.3-bounds-boundary.json
"""

from __future__ import annotations

import json
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdDistGeom


def main() -> None:
    source, target = sys.argv[1], sys.argv[2]
    rows = json.load(open(source))["rows"]
    out = []
    for row in rows:
        mol = Chem.MolFromSmiles(row["smiles"])
        if row["add_hs"]:
            mol = Chem.AddHs(mol)
        bounds = rdDistGeom.GetMoleculeBoundsMatrix(
            mol,
            set15bounds=row["set15"],
            scaleVDW=False,
            doTriangleSmoothing=row["smooth"],
            useMacrocycle14config=row["macrocycle14"],
        )
        out.append({**{k: row[k] for k in ("smiles", "add_hs", "set15", "smooth", "macrocycle14")},
                    "bounds": bounds.tolist()})
    lines = ",\n".join("    " + json.dumps(row) for row in out)
    with open(target, "w") as handle:
        handle.write(f'{{\n  "rdkit_version": "{rdBase.rdkitVersion}",\n  "rows": [\n{lines}\n  ]\n}}\n')


if __name__ == "__main__":
    main()
