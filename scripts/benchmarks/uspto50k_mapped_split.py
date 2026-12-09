#!/usr/bin/env python3
"""Atom-mapped USPTO-50k reactions of one split.

The pinned ml-jku/mhn-react file (``USPTO_50k_MHN_prepro.csv.gz``) carries
the train/valid/test split but no atom-mapped reaction; connorcoley/retrosim's
``data_processed.csv`` carries the mapped ``rxn_smiles`` of the same
Schneider USPTO-50k reactions but no split. A retrosim reaction is put in a
split when its product, maps removed and RDKit-canonical, is the
RDKit-canonical ``prod_smiles`` of rows of that split only (products that
occur in several splits are left out). Writes one mapped reaction SMILES
per line.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def canonical(smiles: str) -> str | None:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--mhn", type=Path, required=True)
    ap.add_argument("--retrosim", type=Path, required=True)
    ap.add_argument("--split", required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    splits: dict[str, set[str]] = {}
    with gzip.open(args.mhn, "rt") as f:
        for row in csv.DictReader(f):
            key = canonical(row["prod_smiles"])
            if key:
                splits.setdefault(key, set()).add(row["split"])
    out, unmatched, shared = [], 0, 0
    with open(args.retrosim, newline="") as f:
        for row in csv.DictReader(f):
            rxn = row["rxn_smiles"]
            key = canonical(rxn.split(">")[-1])
            where = splits.get(key or "")
            if not where:
                unmatched += 1
            elif len(where) > 1:
                shared += 1
            elif args.split in where:
                out.append(rxn)
    args.output.write_text("\n".join(out) + "\n")
    print(
        f"{len(out)} {args.split} reactions; {unmatched} without an MHN product, "
        f"{shared} with a product in several splits",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
