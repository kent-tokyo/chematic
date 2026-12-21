"""Compare a deterministic LMSD sample with chematic and RDKit.

Run with chematic 1.3.10 and RDKit installed: python lmsd_inchikey_comparison.py
LMSD.zip OUTPUT.jsonl. The ZIP is read in place; each selected row is reported.
"""
import hashlib
import json
import re
import sys
import zipfile
from collections import Counter

import chematic
from rdkit import Chem, RDLogger, rdBase

EXPECTED_DATASET_SHA256 = "d95bba9ca112b326855747ec44bc3963be0c0c427a8159e2e492068e8b917065"

RDLogger.DisableLog("rdApp.*")
FIELDS = re.compile(r"^>\s*<([^>]+)>\s*\n([^\n]*)", re.MULTILINE)


def records(path):
    with zipfile.ZipFile(path) as archive, archive.open("structures.sdf") as source:
        parts = []
        for line in source:
            if line.rstrip() == b"$$$$":
                fields = dict(FIELDS.findall(b"".join(parts).decode("utf-8", "replace")))
                parts.clear()
                if all(fields.get(k) for k in ("LM_ID", "SMILES", "INCHI_KEY")):
                    yield fields
            else:
                parts.append(line)


def evaluate(fn):
    try:
        value = fn()
        return {"value": value} if value else {"error": "empty result"}
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}"}


def main():
    source, output = sys.argv[1:]
    with open(source, "rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != EXPECTED_DATASET_SHA256:
        raise ValueError(f"unexpected LMSD dataset SHA-256: {digest}")
    sample = sorted(records(source), key=lambda row: (hashlib.sha256(row["LM_ID"].encode()).digest(), row["LM_ID"]))[:3000]
    if len(sample) != 3000 or len({r["LM_ID"] for r in sample}) != 3000:
        raise ValueError("expected 3000 unique eligible records")
    totals = Counter()
    with open(output, "w", encoding="utf-8") as out:
        for index, row in enumerate(sample):
            smiles = row["SMILES"]
            reference = row["INCHI_KEY"]
            rdkit_mol = Chem.MolFromSmiles(smiles)
            rdkit_key = evaluate(lambda: Chem.MolToInchiKey(rdkit_mol)) if rdkit_mol else {"error": "RDKit parse failed"}
            parsed = evaluate(lambda: chematic.from_smiles(smiles))
            mol = parsed.get("value")
            result = {"id": row["LM_ID"], "category": row.get("CATEGORY"), "smiles": smiles, "lmsd_key": reference, "rdkit": rdkit_key}
            for name, fn in (("nonstandard", lambda: mol.inchikey), ("standard", lambda: mol.standard_inchikey), ("rdkit_model", lambda: mol.standard_inchikey_rdkit_smiles_model)):
                result[name] = evaluate(fn) if mol else {"error": parsed.get("error", "parse failed")}
            for name in ("rdkit", "nonstandard", "standard", "rdkit_model"):
                observed = result[name]
                totals[f"{name}_error" if "error" in observed else f"{name}_lmsd_match" if observed["value"] == reference else f"{name}_lmsd_mismatch"] += 1
                if name != "rdkit" and "value" in observed and "value" in rdkit_key:
                    totals[f"{name}_rdkit_match" if observed["value"] == rdkit_key["value"] else f"{name}_rdkit_mismatch"] += 1
            out.write(json.dumps(result, ensure_ascii=False) + "\n")
            if (index + 1) % 500 == 0:
                print(f"processed {index + 1}", flush=True)
    print(json.dumps({"dataset_sha256": digest, "selection": "smallest SHA-256(LM_ID), 3000 eligible unique records", "chematic": chematic.__version__, "rdkit": rdBase.rdkitVersion, "counts": dict(totals)}, indent=2))


if __name__ == "__main__":
    main()
