#!/usr/bin/env python3
"""Compare raw and RDKit-view MCS on explicitly supplied development rows."""
import argparse
import hashlib
import importlib
import json
import time
from pathlib import Path

import chematic
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--timeout-ms", type=int, default=500)
    parser.add_argument("--rdkit-timeout-seconds", type=int, default=1)
    args = parser.parse_args()
    if args.timeout_ms <= 0 or args.rdkit_timeout_seconds <= 0:
        parser.error("timeouts must be positive")
    RDLogger.DisableLog("rdApp.*")
    data = args.input.read_bytes()
    rows = [json.loads(line) for line in data.splitlines() if line.strip()]
    result = []
    for row in rows:
        entry = {"id": row["id"]}
        try:
            strings = [item["smiles"] for item in row["inputs"]]
            reference = [Chem.MolFromSmiles(text) for text in strings]
            if any(mol is None for mol in reference):
                raise ValueError("RDKit rejected input")
            if row["atom_compare"] not in ("elements", "any") or row["bond_compare"] not in ("order", "any"):
                raise ValueError("unsupported comparison mode")
            atoms = rdFMCS.AtomCompare.CompareElements if row["atom_compare"] == "elements" else rdFMCS.AtomCompare.CompareAny
            bonds = rdFMCS.BondCompare.CompareOrder if row["bond_compare"] == "order" else rdFMCS.BondCompare.CompareAny
            start = time.monotonic()
            match = rdFMCS.FindMCS(reference, atomCompare=atoms, bondCompare=bonds, timeout=args.rdkit_timeout_seconds)
            entry["rdkit"] = {"atoms": match.numAtoms, "bonds": match.numBonds,
                              "timeout": match.canceled, "seconds": time.monotonic() - start}
            for label, use_view in (("raw", False), ("rdkit_view", True)):
                try:
                    molecules = [chematic.from_smiles(text) for text in strings]
                    start = time.monotonic()
                    smarts, timed_out = chematic.find_mcs_smarts_checked(
                        molecules, atom_compare=row["atom_compare"], bond_compare=row["bond_compare"],
                        bond_count_first=True, timeout_ms=args.timeout_ms, rdkit_view=use_view,
                    )
                    query = Chem.MolFromSmarts(smarts) if smarts else None
                    if smarts and query is None:
                        raise ValueError("RDKit rejected returned SMARTS")
                    entry[label] = {"atoms": query.GetNumAtoms() if query else 0,
                                    "bonds": query.GetNumBonds() if query else 0,
                                    "timeout": timed_out, "smarts": smarts,
                                    "source_matches": [mol.HasSubstructMatch(query) for mol in reference] if query else [],
                                    "seconds": time.monotonic() - start}
                except Exception as exc:
                    entry[label] = {"error": f"{type(exc).__name__}: {exc}"}
        except Exception as exc:
            entry["error"] = f"{type(exc).__name__}: {exc}"
        result.append(entry)
    extension = Path(importlib.import_module("chematic.chematic").__file__)
    args.output.write_text(json.dumps({"input_sha256": hashlib.sha256(data).hexdigest(),
        "versions": {"rdkit": rdkit.__version__, "chematic": chematic.__version__},
        "native_extension_sha256": hashlib.sha256(extension.read_bytes()).hexdigest(),
        "timeout_ms": args.timeout_ms, "rdkit_timeout_seconds": args.rdkit_timeout_seconds,
        "rows": result}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
