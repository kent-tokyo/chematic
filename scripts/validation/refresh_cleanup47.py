#!/usr/bin/env python3
"""Compare the recorded 47 Cleanup residuals with a pinned local wheel and RDKit.

Run with the wheel installed in an isolated PYTHONPATH; the loaded extension is
verified byte-for-byte against the named wheel. Results are a diagnostic of
these exposed rows, not a general accuracy estimate or a chemical oracle.
"""
import argparse
import collections
import hashlib
import json
import sys
import zipfile
from pathlib import Path

import chematic
import chematic.chematic as native
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/lib"))
from rdkit_standardization_classification import classify_cleanup_mismatch  # noqa: E402


def sha(data):
    return hashlib.sha256(data).hexdigest()


def compare(case):
    text = case["input"]
    row = {"index": case["index"], "input": text}
    source = Chem.MolFromSmiles(text)
    if source is None:
        row["status"] = "rdkit_input_error"
        return row
    try:
        ref = rdMolStandardize.Cleanup(source)
        normalized = rdMolStandardize.Normalize(source)
        expected = Chem.MolToSmiles(ref, canonical=True, isomericSmiles=True)
        normalized_text = Chem.MolToSmiles(normalized, canonical=True, isomericSmiles=True)
        actual = chematic.from_smiles(text).cleanup().rdkit_smiles
        row.update(actual=actual, expected=expected)
        if actual == expected:
            row["status"] = "exact_smiles"
            return row
        a = Chem.MolFromSmiles(actual)
        b = Chem.MolFromSmiles(expected)
        if a is None or b is None:
            row.update(status="unparseable_result", chematic_reparsed=a is not None, rdkit_reparsed=b is not None)
        elif Chem.MolToSmiles(a, isomericSmiles=True) == Chem.MolToSmiles(b, isomericSmiles=True):
            row["status"] = "canonicalized_match"
        else:
            row["status"] = "different_after_sanitization"
            row["category"], row["support"] = classify_cleanup_mismatch(source, normalized_text, expected, actual, None)
    except Exception as exc:
        row.update(status="error", error=f"{type(exc).__name__}: {exc}")
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if chematic.__version__ != "1.3.3" or rdBase.rdkitVersion != "2025.09.3":
        raise ValueError("expected chematic 1.3.3 and RDKit 2025.09.3")
    extension = Path(native.__file__)
    with zipfile.ZipFile(args.wheel) as wheel:
        name = "chematic/" + extension.name
        if wheel.read(name) != extension.read_bytes():
            raise ValueError("loaded extension does not match wheel")
    corpus = ROOT / "validation/results/rdkit-cleanup-v1.2.2-source-stress-2026-11-21.json"
    rows = json.loads(corpus.read_text())["mismatches"]
    if len(rows) != 47:
        raise ValueError("expected the recorded 47 residuals")
    RDLogger.DisableLog("rdApp.*")
    cases = [compare(row) for row in rows]
    counts = collections.Counter(row["status"] for row in cases)
    categories = collections.Counter(row["category"] for row in cases if "category" in row)
    output = {
        "scope": "47 previously exposed v1.2.2 Cleanup residuals",
        "candidate_version": chematic.__version__, "rdkit_version": rdBase.rdkitVersion,
        "python": sys.version.split()[0], "wheel_sha256": sha(args.wheel.read_bytes()),
        "extension_sha256": sha(extension.read_bytes()), "corpus_sha256": sha(corpus.read_bytes()),
        "counts": dict(counts), "heuristic_categories": dict(categories), "cases": cases,
    }
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"counts": counts, "categories": categories}))


if __name__ == "__main__":
    main()
