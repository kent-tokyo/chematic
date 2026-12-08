#!/usr/bin/env python3
"""Check bond/atom optima from the MCS benchmark against RDKit FMCS."""
import json
import sys
from pathlib import Path
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdFMCS

if rdBase.rdkitVersion != "2025.09.3":
    raise RuntimeError("expected RDKit 2025.09.3")
if len(sys.argv) != 3:
    raise SystemExit("usage: check_rdkit.py INPUT.smi OUTPUT.jsonl")
RDLogger.DisableLog("rdApp.*")
rows = Path(sys.argv[1]).read_text().splitlines()
if len(rows) % 2:
    raise ValueError("expected an even number of input rows")
with Path(sys.argv[2]).open("w") as output:
    for index in range(0, len(rows), 2):
        mols = [Chem.MolFromSmiles(s) for s in rows[index:index + 2]]
        if any(m is None for m in mols):
            result = {"pair": index // 2, "status": "parse_error"}
        else:
            found = rdFMCS.FindMCS(
                mols, maximizeBonds=True, timeout=2,
                atomCompare=rdFMCS.AtomCompare.CompareElements,
                bondCompare=rdFMCS.BondCompare.CompareOrderExact,
            )
            result = {"pair": index // 2, "status": "timeout" if found.canceled else "complete",
                      "atoms": found.numAtoms, "bonds": found.numBonds}
        output.write(json.dumps(result, sort_keys=True) + "\n")
