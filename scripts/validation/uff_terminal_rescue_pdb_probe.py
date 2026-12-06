#!/usr/bin/env python3
"""Exposed-corpus UFF retry diagnostic. Run with a source-built Python wheel."""
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import chematic


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(row):
    out = {"pdb_id": row["pdb_id"], "comp_id": row["comp_id"], "smiles": row["smiles"]}
    start = time.perf_counter()
    try:
        mol = chematic.from_smiles(row["smiles"]).add_hydrogens()
        conformers = mol.rdkit_embed_multiple_confs(1, random_seed=42)
        out["embed_seconds"] = time.perf_counter() - start
        if len(conformers) != 1:
            out["outcome"] = "embedding_failed"
            return out
        start = time.perf_counter()
        report = mol.uff_terminal_angle_rescue(conformers[0], max_iters=200,
                                               gradient_tolerance=0.01, max_trials=16)
        out["retry_seconds"] = time.perf_counter() - start
        out["outcome"] = "returned"
        out["report"] = report
    except Exception as exc:
        out["outcome"] = "exception"
        out["error_type"] = type(exc).__name__
        out["error"] = str(exc)
    return out


def main():
    manifest_path = Path("validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.manifest.json")
    rows = json.loads(manifest_path.read_text())["rows"]
    extension = Path(chematic.__file__).parent / "_chematic.abi3.so"
    if not extension.exists():
        extension = next(Path(chematic.__file__).parent.glob("*.so"))
    metadata = {"record": "metadata", "manifest_sha256": sha256(manifest_path),
                "script_sha256": sha256(__file__), "extension_sha256": sha256(extension),
                "python": sys.version, "platform": platform.platform(),
                "parameters": {"seed": 42, "conformers": 1, "max_iters": 200,
                               "gradient_tolerance": 0.01, "max_trials": 16},
                "input_count": len(rows), "rayon_num_threads": os.environ.get("RAYON_NUM_THREADS")}
    with Path(sys.argv[1]).open("x") as stream:
        stream.write(json.dumps(metadata) + "\n")
        stream.flush()
        for index, row in enumerate(rows):
            result = run(row)
            stream.write(json.dumps({"record": "row", "index": index, **result}) + "\n")
            stream.flush()
            if (index + 1) % 25 == 0:
                print(f"{index + 1}/{len(rows)}", flush=True)


if __name__ == "__main__":
    main()
