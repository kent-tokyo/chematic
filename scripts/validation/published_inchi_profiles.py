#!/usr/bin/env python3
"""Compare all standard InChI profiles against RDKit on the pinned corpus."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys
import zipfile

import chematic
from rdkit import Chem, RDLogger, rdBase

PROFILES = ("standard_inchi", "standard_inchi_rdkit_hydrogen_model",
            "standard_inchi_rdkit_smiles_model")
CORPUS_SHA256 = "f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wheel_contains_loaded_extension(wheel, extension, prefix):
    with zipfile.ZipFile(wheel) as archive:
        name = prefix + Path(extension).name
        return name in archive.namelist() and hashlib.sha256(archive.read(name)).hexdigest() == sha256(Path(extension))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--rdkit-wheel", type=Path, required=True)
    args = parser.parse_args()
    if sha256(args.corpus) != CORPUS_SHA256:
        parser.error("corpus hash mismatch")
    if rdBase.rdkitVersion != "2026.09.3":
        parser.error("RDKit 2026.09.3 is required")
    if not wheel_contains_loaded_extension(args.wheel, chematic.chematic.__file__, "chematic/"):
        parser.error("loaded chematic extension does not match the supplied wheel")
    if not wheel_contains_loaded_extension(args.rdkit_wheel, rdBase.__file__, "rdkit/"):
        parser.error("loaded RDKit extension does not match the supplied wheel")
    RDLogger.DisableLog("rdApp.*")
    rows = args.corpus.read_text(encoding="utf-8").splitlines()
    if len(rows) != 10000 or any(not row.strip() for row in rows):
        parser.error("expected exactly 10,000 nonempty corpus rows")
    counts = {name: {"matches": 0, "errors": 0, "mismatches": 0} for name in PROFILES}
    reference_errors = []
    differences = []
    for index, smiles in enumerate(rows):
        try:
            reference_mol = Chem.MolFromSmiles(smiles)
            reference = Chem.MolToInchi(reference_mol) if reference_mol else None
        except Exception:
            reference = None
        if not reference:
            reference_errors.append(index)
            continue
        try:
            mol = chematic.from_smiles(smiles)
        except Exception as exc:
            for name in PROFILES:
                counts[name]["errors"] += 1
            differences.append({"index": index, "error": f"parse: {exc}"})
            continue
        for name in PROFILES:
            try:
                actual = getattr(mol, name)
                if actual == reference:
                    counts[name]["matches"] += 1
                else:
                    counts[name]["mismatches"] += 1
                    differences.append({"index": index, "profile": name,
                                        "expected": reference, "actual": actual})
            except Exception as exc:
                counts[name]["errors"] += 1
                differences.append({"index": index, "profile": name, "error": str(exc)})
    result = {"corpus_sha256": sha256(args.corpus), "wheel_sha256": sha256(args.wheel),
              "rdkit_wheel_sha256": sha256(args.rdkit_wheel),
              "extension_sha256": sha256(Path(chematic.chematic.__file__)),
              "script_sha256": sha256(Path(__file__)), "python": sys.version,
              "platform": platform.platform(), "chematic": chematic.__version__,
              "rdkit": rdBase.rdkitVersion, "rows": len(rows),
              "reference_errors": reference_errors, "profiles": counts,
              "differences": differences}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"reference_errors": len(reference_errors), "profiles": counts}, sort_keys=True))
    # The pinned RDKit release has one non-output on this exposed corpus.
    if reference_errors != [8341] or any(v["matches"] != 9999 or v["errors"] or v["mismatches"] for v in counts.values()):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
