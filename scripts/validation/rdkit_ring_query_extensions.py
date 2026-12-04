#!/usr/bin/env python3
"""Compare chematic's `@{n}` bond ring-count SMARTS and CXSMARTS `jr:`
joint-ring matches with RDKit.

Both extensions are merged into RDKit master for the release after 2026.09
and are not in any RDKit wheel yet. They are defined over the target's
`RingInfo`, which the next release computes as RDKit 2026.09 does, so this
script emulates them on RDKit 2026.09.x:

* `@{n}` / ranges: `RingInfo.NumBondRings(bond)` compared with the range
  (RDKit's `queryIsBondInNRings`).
* `jr:`: the plain SMARTS matched with `uniquify=False`, then RDKit's
  `MolMatchFinalCheckFunctor::checkJointRings` over `RingInfo.AtomRings()`,
  every `jr:` atom also required to be a ring atom, then uniquified by
  atom set.

Input is the JSONL from
`cargo run -p chematic-smarts --release --example ring_query_extensions_dump`.

    python3 scripts/validation/rdkit_ring_query_extensions.py dump.jsonl
"""

import json
import re
import sys

from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")

BOND_RANGES = [(0, 0), (1, 1), (2, 2), (3, 3), (2, None), (0, 1), (1, 2)]
JR_QUERIES = [
    ("*~*~*", [([0, 2], [])]),
    ("*~*~*", [([0], [2])]),
    ("*~*~*~*", [([0, 1, 3], [2])]),
    ("*~*(~*)~*", [([0, 2], []), ([1, 3], [])]),
    ("[!#1]~[!#1]", [([0], [1])]),
]


def bond_sets(mol, lo, hi):
    ri = mol.GetRingInfo()
    out = []
    for b in mol.GetBonds():
        n = ri.NumBondRings(b.GetIdx())
        if n >= lo and (hi is None or n <= hi):
            out.append(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
    return sorted(out)


def jr_sets(mol, smarts, groups):
    query = Chem.MolFromSmarts(smarts)
    ri = mol.GetRingInfo()
    rings = [set(r) for r in ri.AtomRings()]
    in_ring = [ri.NumAtomRings(a.GetIdx()) > 0 for a in mol.GetAtoms()]
    named = {q for joint, excl in groups for q in joint + excl}
    seen = set()
    for m in mol.GetSubstructMatches(query, uniquify=False, maxMatches=10**7):
        if not all(in_ring[m[q]] for q in named):
            continue
        ok = True
        for joint, excl in groups:
            shared = [r for r in rings if all(m[q] in r for q in joint)]
            if not shared or any(m[q] in r for r in shared for q in excl):
                ok = False
                break
        if ok:
            seen.add(tuple(sorted(m)))
    return sorted(list(s) for s in seen)


def main():
    print("RDKit", rdBase.rdkitVersion)
    rows = bond_rows = jr_rows = 0
    bond_diff = [0] * len(BOND_RANGES)
    jr_diff = [0] * len(JR_QUERIES)
    errors = 0
    examples = []
    for line in open(sys.argv[1]):
        row = json.loads(line)
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            continue
        rows += 1
        for i, (lo, hi) in enumerate(BOND_RANGES):
            got = row["bond"][i]
            if isinstance(got, str):
                errors += 1
                continue
            bond_rows += 1
            if got != bond_sets(mol, lo, hi):
                bond_diff[i] += 1
                if len(examples) < 10:
                    examples.append(("bond", i, row["smiles"]))
        for i, (smarts, groups) in enumerate(JR_QUERIES):
            jr_rows += 1
            if row["jr"][i] != jr_sets(mol, smarts, groups):
                jr_diff[i] += 1
                if len(examples) < 10:
                    examples.append(("jr", i, row["smiles"]))
    print(f"molecules {rows}; refusals {errors}")
    print("bond @{n} diffs per query:", bond_diff, f"of {rows} each")
    print("jr diffs per query:", jr_diff, f"of {rows} each")
    for e in examples:
        print("  ", *e)


if __name__ == "__main__":
    main()
