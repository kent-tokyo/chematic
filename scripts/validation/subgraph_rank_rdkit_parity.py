#!/usr/bin/env python3
"""Compare chematic's RDKit subgraph enumeration and CanonicalRankAtoms with RDKit.

Usage: python scripts/validation/subgraph_rank_rdkit_parity.py CORPUS.smi [--limit N] [--max-len 4]

Lanes: FindAllSubgraphsOfLengthN (len 1..max, ordered), FindUniqueSubgraphsOfLengthN
(useBO True/False), CanonicalRankAtoms (breakTies x includeChirality x includeIsotopes).
Rows whose RDKit model differs in atom count from the input are still compared,
since both sides index the sanitized RDKit model.
"""
import argparse
import itertools
import json
import sys
from collections import Counter

import chematic
from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("corpus")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--max-len", type=int, default=4)
    ap.add_argument("--out")
    args = ap.parse_args()
    smiles = [l.split()[0] for l in open(args.corpus) if l.strip()]
    if args.limit:
        smiles = smiles[: args.limit]
    counts = Counter()
    examples = []
    for smi in smiles:
        rm = Chem.MolFromSmiles(smi)
        if rm is None:
            counts["skipped"] += 1
            continue
        try:
            cmol = chematic.from_smiles(smi)
        except Exception:
            counts["chematic_parse_error"] += 1
            continue
        checks = []
        for n in range(1, args.max_len + 1):
            checks.append((f"all_{n}", lambda n=n: [list(p) for p in Chem.FindAllSubgraphsOfLengthN(rm, n)],
                           lambda n=n: cmol.rdkit_subgraphs_of_length(n)))
            for bo in (True, False):
                checks.append((f"unique_{n}_bo{int(bo)}",
                               lambda n=n, bo=bo: [list(p) for p in Chem.FindUniqueSubgraphsOfLengthN(rm, n, useBO=bo)],
                               lambda n=n, bo=bo: cmol.rdkit_unique_subgraphs_of_length(n, use_bo=bo)))
        for bt, ch, iso in itertools.product((True, False), repeat=3):
            checks.append((f"rank_bt{int(bt)}_ch{int(ch)}_iso{int(iso)}",
                           lambda bt=bt, ch=ch, iso=iso: list(Chem.CanonicalRankAtoms(rm, breakTies=bt, includeChirality=ch, includeIsotopes=iso)),
                           lambda bt=bt, ch=ch, iso=iso: cmol.rdkit_canonical_rank_atoms(break_ties=bt, include_chirality=ch, include_isotopes=iso)))
        for name, want_fn, got_fn in checks:
            want = want_fn()
            try:
                got = got_fn()
            except ValueError as exc:
                got = {"error": str(exc)}
            ok = want == got
            counts[(name, ok)] += 1
            if not ok and len(examples) < 20:
                examples.append({"smiles": smi, "lane": name, "rdkit": want, "chematic": got})
    lanes = {}
    for key, v in counts.items():
        if isinstance(key, tuple):
            lanes.setdefault(key[0], {})["exact" if key[1] else "differ"] = v
    report = {"rdkit": rdBase.rdkitVersion, "chematic": chematic.__version__, "rows": len(smiles),
              "other": {k: v for k, v in counts.items() if not isinstance(k, tuple)},
              "lanes": lanes, "examples": examples}
    print(json.dumps({"rows": len(smiles), "other": report["other"],
                      "differ": {k: v.get("differ", 0) for k, v in lanes.items() if v.get("differ")}}, indent=1))
    if args.out:
        json.dump(report, open(args.out, "w"), indent=1)
    sys.exit(1 if any(v.get("differ") for v in lanes.values()) else 0)


if __name__ == "__main__":
    main()
