#!/usr/bin/env python3
"""Adjudicate the 32 Cleanup `chemical_difference` residuals by fixed criteria.

Runs the Rust `cleanup_rdkit_dump` example (the same Cleanup path as the
bindings) on the recorded inputs and on its own outputs, and RDKit
`MolStandardize.Cleanup` on the same inputs. Each row receives one verdict
from objective checks: formula and net-charge conservation of the written
SMILES (reparsed with RDKit), RDKit's in-memory product formula, and whether
a second Cleanup of each output returns the same string. These criteria do
not decide which charge or hydrogen placement is chemically preferable when
both outputs pass them; such rows are recorded as accepted divergences.

    cargo build --release -p chematic-chem --example cleanup_rdkit_dump
    python3 scripts/validation/adjudicate_cleanup32.py \
        --dump-bin target/release/examples/cleanup_rdkit_dump --output out.json
"""
import argparse
import collections
import hashlib
import json
import subprocess
from pathlib import Path

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "validation/results/cleanup47-rdkit-2025-2026-12-09"


def chematic_cleanup(binary, smiles):
    text = "".join(s + "\n" for s in smiles)
    done = subprocess.run([binary], input=text, capture_output=True, text=True, check=True)
    rows = [json.loads(line) for line in done.stdout.splitlines()]
    return [(row.get("cleanup") or {}).get("Ok") for row in rows]


def summary(smiles):
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return None
    return rdMolDescriptors.CalcMolFormula(mol), Chem.GetFormalCharge(mol)


def rdkit_cleanup(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else rdMolStandardize.Cleanup(mol)


def verdict(row):
    if not (row["chematic_conserves"] and row["chematic_fixed_point"]):
        return "chematic_defect"
    if not (row["rdkit_string_conserves"] and row["rdkit_in_memory_formula_conserved"]):
        return "rdkit_output_not_conserving"
    if not row["rdkit_fixed_point"]:
        return "rdkit_not_fixed_point"
    return "accepted_policy_divergence"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dump-bin", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    memory = json.loads((RECORD / "in-memory.json").read_text(encoding="utf-8"))
    selected = {r["index"] for r in memory["rows"] if r["assessment"] == "chemical_difference"}
    cases = [
        c
        for c in json.loads((RECORD / "results.json").read_text(encoding="utf-8"))["cases"]
        if c["index"] in selected
    ]
    first = chematic_cleanup(args.dump_bin, [c["input"] for c in cases])
    second = chematic_cleanup(args.dump_bin, [s or "" for s in first])
    rows = []
    for case, ours, again in zip(cases, first, second):
        source = summary(case["input"])
        product = rdkit_cleanup(case["input"])
        written = Chem.MolToSmiles(product)
        repeat = rdkit_cleanup(written)
        theirs = summary(written)
        mine = summary(ours)
        row = {
            "index": case["index"],
            "input": case["input"],
            "prior_category": case.get("category"),
            "chematic": ours,
            "rdkit": written,
            "input_formula": source[0],
            "input_charge": source[1],
            "chematic_conserves": mine == source,
            "chematic_fixed_point": again == ours,
            "rdkit_string_reparseable": theirs is not None,
            "rdkit_string_conserves": theirs == source,
            "rdkit_in_memory_formula_conserved": rdMolDescriptors.CalcMolFormula(product)
            == source[0],
            "rdkit_fixed_point": repeat is not None and Chem.MolToSmiles(repeat) == written,
        }
        row["verdict"] = verdict(row)
        rows.append(row)
    binary = Path(args.dump_bin).read_bytes()
    result = {
        "scope": "32 chemical_difference rows of the 47 exposed Cleanup residuals",
        "rdkit_version": rdkit.__version__,
        "dump_binary_sha256": hashlib.sha256(binary).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "counts": dict(sorted(collections.Counter(r["verdict"] for r in rows).items())),
        "rows": rows,
    }
    Path(args.output).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    print(result["counts"])


if __name__ == "__main__":
    main()
