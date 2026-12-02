#!/usr/bin/env python3
"""Compare the pinned MCS ring cases with RDKit in both input orders."""
import argparse
import hashlib
import json
from pathlib import Path

import chematic
from rdkit import Chem, rdBase
from rdkit.Chem import rdFMCS


def run_case(case, reverse):
    inputs = case["inputs"][::-1] if reverse else case["inputs"]
    mols = [chematic.from_smiles(smiles) for smiles in inputs]
    oracle = [Chem.MolFromSmiles(smiles) for smiles in inputs]
    negative = Chem.MolFromSmiles(case["negative"])
    smarts, timed_out = chematic.find_mcs_smarts_checked(
        mols, ring_matches_ring_only=True, bond_count_first=True, timeout_ms=2000
    )
    reference = rdFMCS.FindMCS(oracle, ringMatchesRingOnly=True, timeout=2)
    query = Chem.MolFromSmarts(smarts) if smarts else None
    ref_query = Chem.MolFromSmarts(reference.smartsString) if reference.smartsString else None
    counts = [query.GetNumAtoms(), query.GetNumBonds()] if query else [0, 0]
    return {
        "inputs": inputs,
        "negative": case["negative"],
        "smarts": smarts,
        "reference_smarts": reference.smartsString,
        "counts": counts,
        "reference_counts": [reference.numAtoms, reference.numBonds],
        "timed_out": timed_out,
        "reference_canceled": reference.canceled,
        "source_matches": [mol.HasSubstructMatch(query) for mol in oracle] if query else [],
        "negative_matches": negative.HasSubstructMatch(query) if query else False,
        "reference_negative_matches": negative.HasSubstructMatch(ref_query) if ref_query else False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    fixture = Path("validation/mcs-ring-constraints-v1.json")
    data = fixture.read_bytes()
    rows = [run_case(case, reverse) for case in json.loads(data) for reverse in (False, True)]
    failures = [row for row in rows if (
        row["counts"] != row["reference_counts"]
        or row["timed_out"] or row["reference_canceled"]
        or (row["smarts"] and not all(row["source_matches"]))
        or row["negative_matches"] != row["reference_negative_matches"]
    )]
    args.output.write_text(json.dumps({
        "fixture_sha256": hashlib.sha256(data).hexdigest(),
        "chematic": chematic.__version__,
        "rdkit": rdBase.rdkitVersion,
        "failures": len(failures),
        "rows": rows,
    }, indent=2) + "\n")
    print(f"{len(rows)} cases, {len(failures)} failures")
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
