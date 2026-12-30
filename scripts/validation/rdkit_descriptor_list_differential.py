#!/usr/bin/env python3
"""Compare `Mol.rdkit_descriptors()` with RDKit `Descriptors.CalcMolDescriptors`.

Usage: rdkit_descriptor_list_differential.py [--limit N] [--input raw|rdkit]
       [--corpus FILE --column N]

Each corpus row is parsed by RDKit; rows RDKit rejects are skipped. With
`--input rdkit` chematic reads RDKit's canonical SMILES, otherwise the corpus
SMILES. A value agrees when both are NaN or they are within 1e-6 (relative
or absolute). Prints a JSON summary with the first differing row per name.
"""
import argparse
import json
import math
import pathlib
import sys

import chematic
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

ROOT = pathlib.Path(__file__).resolve().parents[2]
CORPUS = ROOT / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"


def agree(a, b):
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-6)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--input", choices=["raw", "rdkit"], default="raw")
    parser.add_argument("--corpus", type=pathlib.Path, default=CORPUS)
    parser.add_argument("--column", type=int, default=0, help="whitespace column of the SMILES")
    parser.add_argument("--check", action="store_true", help="fail on differences or an empty comparison")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    names = [n for n, _ in Descriptors._descList]
    assert tuple(names) == chematic.RDKIT_DESCRIPTOR_NAMES, "descriptor list changed"
    lines = [l.split()[args.column] for l in args.corpus.read_text().splitlines() if l.strip()]
    selected = lines[: args.limit]
    rows = differing_rows = 0
    first = {}
    failures = []
    counts = dict.fromkeys(names, 0)
    for smiles in selected:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        rows += 1
        text = Chem.MolToSmiles(mol) if args.input == "rdkit" else smiles
        want = Descriptors.CalcMolDescriptors(mol)
        try:
            got = chematic.from_smiles(text).rdkit_descriptors()
        except Exception as error:  # report the row, keep comparing the rest
            failures.append({"smiles": text, "error": f"{type(error).__name__}: {error}"})
            continue
        bad = [n for n in names if not agree(float(want[n]), got[n])]
        differing_rows += bool(bad)
        for n in bad:
            counts[n] += 1
            first.setdefault(n, {"smiles": text, "rdkit": float(want[n]), "chematic": got[n]})
    print(json.dumps({
        "rdkit": rdkit.__version__,
        "chematic": chematic.__version__,
        "input": args.input,
        "input_rows": len(selected),
        "rdkit_parse_skipped": len(selected) - rows,
        "rows": rows,
        "chematic_failures": {"rows": len(failures), "first": failures[:20]},
        "rows_with_any_difference": differing_rows,
        "names_all_equal": sum(1 for n in names if counts[n] == 0),
        "differences": {n: {"rows": counts[n], "first": first[n]} for n in names if counts[n]},
    }, indent=2, default=str))
    if args.check and (rows == 0 or differing_rows or failures):
        sys.exit(1)


if __name__ == "__main__":
    main()
