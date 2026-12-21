"""Generate an independent reference key from each raw LMSD Molfile."""
import argparse
import hashlib
import json
from collections import Counter

from rdkit import RDLogger, rdBase
from rdkit.Chem import rdinchi

from lmsd_inchikey_comparison import EXPECTED_DATASET_SHA256, sdf_records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("output")
    args = parser.parse_args()
    with open(args.archive, "rb") as source:
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    if digest != EXPECTED_DATASET_SHA256:
        raise ValueError(f"unexpected LMSD dataset SHA-256: {digest}")

    totals = Counter()
    RDLogger.DisableLog("rdApp.*")
    with open(args.output, "w", encoding="utf-8") as out:
        for record, fields in sdf_records(args.archive):
            molfile, separator, _ = record.partition("M  END")
            inchi, code, message, log, _ = (
                rdinchi.MolBlockToInchi(molfile + separator + "\n")
                if separator else ("", -1, "missing M  END", "", "")
            )
            key = rdinchi.InchiToInchiKey(inchi) if inchi else None
            registered = fields.get("INCHI_KEY") or None
            status = (
                "error" if not key else
                "no_registered_key" if not registered else
                "match" if key == registered else "mismatch"
            )
            totals["records"] += 1
            totals[status] += 1
            if not fields.get("SMILES"):
                totals[f"missing_smiles_{status}"] += 1
            out.write(json.dumps({
                "id": fields.get("LM_ID"), "status": status, "registered": registered,
                "key": key, "inchi": inchi, "return_code": code,
                "message": message, "error_log": log if not key else None,
            }) + "\n")
    print(json.dumps({
        "rdkit": rdBase.rdkitVersion, "dataset_sha256": digest, "counts": dict(totals),
    }, indent=2))


if __name__ == "__main__":
    main()
