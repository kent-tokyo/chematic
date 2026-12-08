#!/usr/bin/env python3
"""Verify each emitted MCS SMARTS against both inputs using RDKit."""
import json
import sys
from pathlib import Path
from rdkit import Chem, RDLogger, rdBase

if rdBase.rdkitVersion != "2025.09.3":
    raise RuntimeError("expected RDKit 2025.09.3")
if len(sys.argv) != 4:
    raise SystemExit("usage: verify_queries.py INPUT.smi BENCH.jsonl OUTPUT.jsonl")
RDLogger.DisableLog("rdApp.*")
inputs = Path(sys.argv[1]).read_text().splitlines()
rows = [json.loads(s) for s in Path(sys.argv[2]).read_text().splitlines()]
with Path(sys.argv[3]).open("w") as output:
    for row in rows:
        result = {"pair": row["pair"], "repeat": row.get("repeat")}
        pair = inputs[2 * row["pair"]:2 * row["pair"] + 2]
        mols = [Chem.MolFromSmiles(s) for s in pair]
        for arm in ("chematic", "oxidane"):
            data = row.get(arm, {})
            smarts = data.get("smarts")
            query = Chem.MolFromSmarts(smarts) if smarts else None
            if data.get("status") != "complete":
                result[arm] = {"status": "not_complete"}
            elif query is None or any(m is None for m in mols):
                result[arm] = {"status": "parse_failure"}
            else:
                shape = (query.GetNumAtoms(), query.GetNumBonds())
                matches = [m.HasSubstructMatch(query) for m in mols]
                result[arm] = {"status": "valid" if all(matches) and shape == (data["atoms"], data["bonds"]) else "mismatch",
                               "query_atoms": shape[0], "query_bonds": shape[1], "matches": matches}
        output.write(json.dumps(result, sort_keys=True) + "\n")
