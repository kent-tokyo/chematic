#!/usr/bin/env python3
"""Compare source tolerance-probe SDF outputs with saved SMILES graphs."""
import argparse
import hashlib
import json
from pathlib import Path
from rdkit import Chem, RDLogger
from xyz_bond_inference_differential import compare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("outputs", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    content = args.cases.read_bytes()
    reference = json.loads(content)
    source = json.loads(args.outputs.read_text())
    rows = {row["index"]: row for row in reference["cases"]}
    if len(rows) != len(reference["cases"]):
        raise ValueError("duplicate case index")
    keys = set()
    results = []
    for row in source:
        index, tol = row["index"], row["tolerance"]
        if (
            index not in rows
            or tol not in (0.2, 0.25, 0.3, 0.35, 0.4)
            or (index, tol) in keys
        ):
            raise ValueError("unexpected or duplicate probe row")
        keys.add((index, tol))
        result = row["result"]
        if result["status"] == "ok":
            entry = rows[index]
            if "reference_molblock" in entry:
                mol = Chem.MolFromMolBlock(entry["reference_molblock"], removeHs=False)
            else:
                mol = Chem.MolFromSmiles(entry["smiles"])
                if mol is not None:
                    mol = Chem.AddHs(mol)
            if mol is None:
                raise ValueError(f"reference parse failed at {index}")
            result = compare(mol, result["sdf"])
        results.append({"index": index, "tolerance": tol, "result": result})
    if len(keys) != len(rows) * 5:
        raise ValueError("missing probe rows")
    args.output.write_text(
        json.dumps(
            {"cases_sha256": hashlib.sha256(content).hexdigest(), "rows": results},
            indent=1,
            allow_nan=False,
        )
        + "\n"
    )
    for tol in (0.2, 0.25, 0.3, 0.35, 0.4):
        group = [row["result"] for row in results if row["tolerance"] == tol]
        print(
            tol,
            "ok",
            sum(r["status"] == "ok" for r in group),
            "connectivity",
            sum(r.get("connectivity_equal", False) for r in group),
            "bonds",
            sum(r.get("bond_types_equal", False) for r in group),
        )


if __name__ == "__main__":
    main()
