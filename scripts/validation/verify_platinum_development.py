#!/usr/bin/env python3
"""Verify development record names/scaffolds without scoring reserved data."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold

EXPECTED_GZ = "8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--split", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    raw = args.source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != EXPECTED_GZ:
        raise ValueError("unexpected archive hash")
    split_bytes = args.split.read_bytes()
    split = json.loads(split_bytes)
    dev = {r["index"]: r for r in split["rows"] if r.get("split") == "development"}
    if len(dev) != sum(r.get("split") == "development" for r in split["rows"]):
        raise ValueError("duplicate development index")
    result = []
    with gzip.open(args.source, "rb") as stream:
        for index, mol in enumerate(Chem.ForwardSDMolSupplier(stream, removeHs=False)):
            if index not in dev:
                continue
            expected = dev[index]
            row = {"index": index, "name": expected["name"], "status": "error"}
            try:
                if mol is None or mol.GetProp("_Name") != expected["name"]:
                    raise ValueError("name or parse mismatch")
                graph = Chem.MolFromSmiles(
                    Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
                )
                scaffold = MurckoScaffold.MurckoScaffoldSmiles(
                    mol=graph, includeChirality=False
                )
                actual = hashlib.sha256(scaffold.encode()).hexdigest()
                if actual != expected["scaffold_sha256"]:
                    raise ValueError("scaffold hash mismatch")
                row.update(status="ok", scaffold_sha256=actual)
            except Exception as exc:
                row["error"] = f"{type(exc).__name__}: {exc}"
            result.append(row)
    if len(result) != len(dev):
        raise ValueError("missing development records")
    output = {
        "mirror_archive_sha256": EXPECTED_GZ,
        "split_sha256": hashlib.sha256(split_bytes).hexdigest(),
        "rdkit": rdBase.rdkitVersion,
        "rows": result,
    }
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + "\n")
    print(
        "development", len(result), "verified", sum(r["status"] == "ok" for r in result)
    )


if __name__ == "__main__":
    main()
