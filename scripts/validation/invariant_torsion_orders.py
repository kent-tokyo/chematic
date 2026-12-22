#!/usr/bin/env python3
"""Check that ``invariant_torsion_sparse_counts`` ignores atom order.

Takes the first ``--molecules`` SMILES of the input that contain a three-membered
ring and compares the counts across random atom orders written by RDKit. The
RDKit-compatible counts are tallied too, to show how often order matters there.
"""

import argparse
import json
import sys

import chematic
from rdkit import Chem, RDLogger


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("smiles", help="one SMILES per line")
    parser.add_argument("--molecules", type=int, default=1000)
    parser.add_argument("--orders", type=int, default=5)
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    ring = Chem.MolFromSmarts("*1~*~*1")
    checked = spellings = differ = compatible_differ = skipped = 0
    examples = []
    with open(args.smiles) as lines:
        for line in lines:
            if checked >= args.molecules:
                break
            text = line.split()[0] if line.split() else ""
            mol = Chem.MolFromSmiles(text) if "1" in text else None
            if mol is None or not mol.HasSubstructMatch(ring):
                continue
            variants = [text] + list(
                Chem.MolToRandomSmilesVect(mol, args.orders, randomSeed=checked + 1)
            )
            try:
                parsed = [chematic.from_smiles(v) for v in variants]
                invariant = [p.invariant_torsion_sparse_counts() for p in parsed]
                compatible = [p.rdkit_torsion_sparse_counts() for p in parsed]
            except ValueError:
                skipped += 1
                continue
            checked += 1
            spellings += len(variants)
            if any(c != invariant[0] for c in invariant):
                differ += 1
                examples.append(text)
            compatible_differ += any(c != compatible[0] for c in compatible)
    result = {
        "molecules": checked,
        "spellings": spellings,
        "invariant_differ": differ,
        "rdkit_compatible_differ": compatible_differ,
        "skipped": skipped,
        "examples": examples[:10],
    }
    print(json.dumps(result, indent=1))
    if checked < args.molecules or differ:
        sys.exit(1)


if __name__ == "__main__":
    main()
