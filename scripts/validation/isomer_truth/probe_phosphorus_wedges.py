#!/usr/bin/env python3
"""Grade RDKit-generated 2D phosphorus wedges against a SMILES truth set.

The input is a line-separated SMILES corpus. Only lines containing `[P@` are
selected. RDKit is used to draw inputs, never to grade chematic's output. A
drawn input must first match the source according to the toolkit-free referee.
Run this command under an external process deadline for untrusted corpora.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def select_source(path: Path, expected_sha256: str, max_matches: int):
    """Read and hash the whole corpus before returning any selected rows."""
    digest = hashlib.sha256()
    selected = []
    with path.open("rb") as source:
        for number, line in enumerate(source, 1):
            digest.update(line)
            if b"[P@" in line:
                if len(selected) == max_matches:
                    raise ValueError("matching input exceeds max_matches")
                selected.append((number, line.decode("utf-8").strip()))
    actual = digest.hexdigest()
    if actual != expected_sha256:
        raise ValueError("input corpus hash differs from expected SHA-256")
    return selected


def grade_case(number, source, adapter):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from referee import identity, molfile, smiles
    import runner

    row = {"source_line": number, "smiles": source}
    try:
        molecule = Chem.MolFromSmiles(source)
        if molecule is None:
            raise ValueError("RDKit could not parse source SMILES")
        row["p3_centers"] = sum(
            atom.GetSymbol() == "P" and atom.GetDegree() == 3
            and atom.GetFormalCharge() == 0
            and atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            and all(bond.GetBondType() == Chem.BondType.SINGLE for bond in atom.GetBonds())
            for atom in molecule.GetAtoms()
        )
        truth = smiles.parse(source)
        if truth.flags:
            raise ValueError(f"source referee flags: {truth.flags}")
        AllChem.Compute2DCoords(molecule)
        block = Chem.MolToMolBlock(molecule)
        drawn = molfile.parse(block)
        if drawn.flags:
            raise ValueError(f"drawing referee flags: {drawn.flags}")
        row["input_grade"] = identity.grade(truth, drawn)
        if row["input_grade"]["outcome"] != "correct":
            row["status"] = "excluded_generated_input"
            return row
        row["status"] = "eligible"
        row["result"] = runner.grade_path(adapter, truth, {"mol": block}, "mol", "smi")
    except Exception as exc:  # Inputs outside the referee model are not successes.
        row.update(status="excluded", reason=f"{type(exc).__name__}: {str(exc)[:200]}")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corpus", type=Path)
    parser.add_argument("--sha256", required=True, help="expected SHA-256 of the full corpus")
    parser.add_argument("--max-matches", type=int, default=1000)
    args = parser.parse_args()
    if args.max_matches < 1:
        parser.error("max-matches must be positive")
    selected = select_source(args.corpus, args.sha256, args.max_matches)
    from rdkit import rdBase
    import adapters

    adapter = adapters.ChematicAdapter()
    print(json.dumps({"corpus_sha256": args.sha256, "rdkit_version": rdBase.rdkitVersion,
                      "chematic_version": adapter.version,
                      "rows": [grade_case(n, s, adapter) for n, s in selected]}, indent=2))


if __name__ == "__main__":
    main()
