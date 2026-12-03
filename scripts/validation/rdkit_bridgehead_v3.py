#!/usr/bin/env python3
"""Compare chematic's `bridgehead_atoms` with RDKit's unified bridgehead
definition (`MolOps::findBridgeheadAtoms`, `CalcNumBridgeheadAtoms` 3.0.0),
merged into RDKit master for the release after 2026.09 and not in any
wheel yet.

The definition is ported line by line from RDKit's Code/GraphMol/
Bridgeheads.cpp over RDKit 2026.09's `RingInfo` (the ring list the next
release uses), so this checks chematic's rings and implementation against
RDKit's rings. It also reports how often the count differs from RDKit
2026.09's `CalcNumBridgeheadAtoms` (2.0.0).

    cargo run -p chematic-chem --release --example bridgehead_v3_dump -- corpus.smi > dump.jsonl
    python3 scripts/validation/rdkit_bridgehead_v3.py dump.jsonl
"""

import json
import sys

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")


def rdkit_v3_atoms(mol):
    ri = mol.GetRingInfo()
    bond_rings = [set(r) for r in ri.BondRings()]
    atom_rings = [set(r) for r in ri.AtomRings()]
    found = set()
    for i in range(len(bond_rings)):
        for j in range(i + 1, len(bond_rings)):
            shared = bond_rings[i] & bond_rings[j]
            if len(shared) < 2:
                continue
            union = bond_rings[i] | bond_rings[j]
            common = set()
            for bi in shared:
                b = mol.GetBondWithIdx(bi)
                for ai in (b.GetBeginAtomIdx(), b.GetEndAtomIdx()):
                    n = sum(1 for nb in mol.GetAtomWithIdx(ai).GetBonds() if nb.GetIdx() in union)
                    if n >= 3 and ai in atom_rings[i] and ai in atom_rings[j]:
                        common.add(ai)
            if len(common) == 2:
                found |= common
    return sorted(found)


def main():
    print("RDKit", rdBase.rdkitVersion)
    rows = diff = v2_vs_v3 = with_bh = 0
    v2_diff = 0
    for line in open(sys.argv[1]):
        row = json.loads(line)
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            continue
        rows += 1
        expected = rdkit_v3_atoms(mol)
        if expected:
            with_bh += 1
        if row["v3"] != expected:
            diff += 1
            if diff <= 10:
                print("  diff", row["smiles"], row["v3"], expected)
        v2 = rdMolDescriptors.CalcNumBridgeheadAtoms(mol)
        if v2 != len(expected):
            v2_vs_v3 += 1
        if v2 != row["v2"]:
            v2_diff += 1
    print(f"molecules {rows}; with bridgeheads (v3) {with_bh}")
    print(f"chematic v3 atoms != RDKit-next port: {diff}")
    print(f"RDKit 2026.09 count (2.0.0) != v3 count: {v2_vs_v3}")
    print(f"chematic num_bridgehead_atoms != RDKit 2026.09 count: {v2_diff}")


if __name__ == "__main__":
    main()
