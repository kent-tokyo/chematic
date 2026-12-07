#!/usr/bin/env python3
"""Repeat failed 200-iteration exposed PDB rows from seed 42 at 1000 iterations."""
import hashlib
import json
import sys
import time
from pathlib import Path

import chematic

source = Path(sys.argv[1])
records = [json.loads(line) for line in source.read_text().splitlines()]
rows = [r for r in records[1:] if r["outcome"] == "returned" and not r["report"]["passes_screen"]]
with Path(sys.argv[2]).open("x") as stream:
    stream.write(json.dumps({"record": "metadata", "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                             "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                             "input_count": len(rows), "max_iters": 1000}) + "\n")
    for index, row in enumerate(rows):
        out = {"record": "row", "source_index": row["index"], "pdb_id": row["pdb_id"], "comp_id": row["comp_id"]}
        try:
            mol = chematic.from_smiles(row["smiles"]).add_hydrogens()
            coords = mol.rdkit_embed_multiple_confs(1, random_seed=42)
            if len(coords) != 1:
                raise ValueError("seed 42 embedding did not return one conformer")
            start = time.perf_counter()
            out["report"] = mol.uff_terminal_angle_rescue(coords[0], max_iters=1000,
                                                          gradient_tolerance=0.01, max_trials=16)
            out["retry_seconds"] = time.perf_counter() - start
            out["outcome"] = "returned"
        except Exception as exc:
            out["outcome"] = "exception"
            out["error"] = f"{type(exc).__name__}: {exc}"
        stream.write(json.dumps(out) + "\n")
        stream.flush()
        if (index + 1) % 25 == 0:
            print(f"{index + 1}/{len(rows)}", flush=True)
