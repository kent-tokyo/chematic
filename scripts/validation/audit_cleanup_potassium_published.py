#!/usr/bin/env python3
"""Compare a recorded potassium/phenol Cleanup residual on published packages."""

import argparse
import hashlib
import json
from pathlib import Path
import zipfile

import chematic
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

CASES = (
    "CCCCc1cccc([3CH](C)C)c1O.[K]",
    "Oc1ccccc1.[K]",
    "CO.[K]",
    "O.[K]",
)
WHEEL_SHA256 = "04609f8495e54e69b0acdc4d8177a518b80b7aaef302aeeb1ab1e1609c70ef5d"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if chematic.__version__ != "1.3.5" or rdkit.__version__ != "2026.09.3":
        raise ValueError("requires chematic 1.3.5 and RDKit 2026.09.3")
    if hashlib.sha256(args.wheel.read_bytes()).hexdigest() != WHEEL_SHA256:
        raise ValueError("unexpected wheel SHA-256")
    root = Path(chematic.__file__).resolve().parent.parent
    with zipfile.ZipFile(args.wheel) as wheel:
        names = [n for n in wheel.namelist() if n.startswith("chematic/") and not n.endswith("/")]
        if not names or any(not (root / n).is_file() or (root / n).read_bytes() != wheel.read(n) for n in names):
            raise ValueError("installed package differs from wheel")
    RDLogger.DisableLog("rdApp.*")
    rows = []
    for smiles in CASES:
        source = chematic.from_smiles(smiles)
        candidate = source.cleanup()
        reference = Chem.MolFromSmiles(smiles)
        if reference is None:
            raise ValueError(f"RDKit refused input {smiles}")
        cleaned = rdMolStandardize.Cleanup(reference)
        rows.append({
            "input": smiles,
            "chematic": {"input_formula": source.formula, "output_formula": candidate.formula,
                         "output_smiles": candidate.rdkit_smiles},
            "rdkit": {"input_formula": rdMolDescriptors.CalcMolFormula(reference),
                      "output_formula": rdMolDescriptors.CalcMolFormula(cleaned),
                      "output_smiles": Chem.MolToSmiles(cleaned)},
        })
    report = {"chematic_version": chematic.__version__, "wheel_sha256": WHEEL_SHA256,
              "installed_package_files_verified": len(names), "rdkit_version": rdkit.__version__,
              "rows": rows}
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
