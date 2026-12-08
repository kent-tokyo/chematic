#!/usr/bin/env python3
"""Apply USPTO-50k reaction templates with RDKit and chematic and compare
the products.

Input: the USPTO-50k table with rdchiral-style retro templates published by
ml-jku/mhn-react (``data/USPTO_50k_MHN_prepro.csv.gz``; columns
``prod_smiles``, ``reactants_can``, ``split``, ``reaction_smarts``). The file
is not vendored; ``--data`` is pinned by SHA-256 in the output.

Lanes, for every row of the chosen split and row range:

* ``retro_self``: the retro template applied to the row's own product;
* ``retro_cross``: the same template applied to ``--cross`` other products
  of the split, drawn with a seeded generator;
* ``forward_self``: the template turned around (``products>>reactants``
  becomes ``reactants>>products``) applied to the row's own reactants, in
  every order of the reactant molecules when the template has more than
  one reactant slot.

RDKit side: ``ReactionFromSmarts`` + ``RunReactants`` (``maxProducts``
1000); each product set is kept when every product passes RDKit's
``SanitizeMol`` and is written as canonical SMILES. chematic side:
``run_smirks_checked(..., rdkit_compat=True)`` on the same input SMILES
(RDKit canonical), its products read back by RDKit and written the same
way. Outcomes per application:

* ``exact``: the same set of product sets (both may be empty);
* ``both_none_refused``: RDKit has no sanitizable product and chematic
  refuses with a typed reason;
* ``chematic_refused``: chematic refuses and RDKit has products;
* ``rdkit_reactant_order_dependent``: the sets differ, and RDKit gives
  chematic's set when the same reaction lists its reactant templates (and
  the reactants) in another order: RDKit resets an unspecified product
  double bond only on its first reactant pass (RDKit #9691), so its answer
  depends on that order and chematic's does not;
* ``differ``: anything else.

Pass for a pre-registered run: zero ``differ`` and zero
``chematic_refused`` in every lane.
"""

from __future__ import annotations

import argparse
import gzip
import csv
import hashlib
import io
import itertools
import json
import random
import sys
import time
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

import chematic

RDLogger.DisableLog("rdApp.*")
MAX_PRODUCTS = 1000


def canonical(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else Chem.MolToSmiles(mol)


def sanitized_key(mols) -> tuple[str, ...] | None:
    out = []
    for mol in mols:
        mol = Chem.Mol(mol)
        try:
            Chem.SanitizeMol(mol)
            mol = Chem.RemoveHs(mol)
        except Exception:
            return None
        out.extend(Chem.MolToSmiles(mol).split("."))
    return tuple(sorted(out))


def rdkit_products(rxn, smiles: list[str]) -> set:
    mols = tuple(Chem.MolFromSmiles(s) for s in smiles)
    values = set()
    for product_set in rxn.RunReactants(mols, MAX_PRODUCTS):
        key = sanitized_key(product_set)
        if key is not None:
            values.add(key)
    return values


def chematic_products(smirks: str, smiles: list[str]) -> tuple[str, str | None, set | None]:
    try:
        reactants = [chematic.from_smiles(s) for s in smiles]
        result = chematic.run_smirks_checked(smirks, reactants, rdkit_compat=True)
    except ValueError as exc:
        return "error", str(exc), None
    status = result["status"]
    if status in {"typed_refusal", "typed_unsupported"}:
        return status, result.get("reason"), None
    values = set()
    for product_set in result.get("products", []):
        mols = [Chem.MolFromSmiles(p.smiles, sanitize=False) for p in product_set]
        if any(m is None for m in mols):
            continue
        key = sanitized_key(mols)
        if key is not None:
            values.add(key)
    return status, result.get("reason"), values


def classify(want: set, got: set | None) -> str:
    if got is None:
        return "chematic_refused" if want else "both_none_refused"
    return "exact" if want == got else "differ"


def rdkit_order_dependent(rxn, smiles: list[str], want: set, got: set) -> bool:
    """Whether RDKit gives ``got`` with its reactant templates (and the
    reactants) in some other order."""
    n = rxn.GetNumReactantTemplates()
    for order in itertools.permutations(range(n)):
        if list(order) == list(range(n)):
            continue
        other = AllChem.ChemicalReaction()
        for i in order:
            other.AddReactantTemplate(rxn.GetReactantTemplate(i))
        for i in range(rxn.GetNumProductTemplates()):
            other.AddProductTemplate(rxn.GetProductTemplate(i))
        other.Initialize()
        permuted = rdkit_products(other, [smiles[i] for i in order])
        if permuted != want and permuted == got:
            return True
    return False


def reverse_template(smirks: str) -> str:
    left, agents, right = smirks.split(">")
    return f"{right}>{agents}>{left}"


def load_rows(path: Path, split: str) -> list[dict]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        return [row for row in csv.DictReader(handle) if row["split"] == split]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True, help="USPTO_50k_MHN_prepro.csv.gz")
    ap.add_argument("--split", required=True, choices=["train", "valid", "test"])
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--count", type=int, default=None)
    ap.add_argument("--cross", type=int, default=5)
    ap.add_argument("--seed", type=int, default=20261208)
    ap.add_argument("--lanes", default="retro_self,retro_cross,forward_self")
    ap.add_argument("--output", type=Path, required=True, help="summary JSON")
    ap.add_argument("--rows", type=Path, required=True, help="JSONL of non-exact applications")
    args = ap.parse_args()
    lanes = set(args.lanes.split(","))

    data_sha256 = hashlib.sha256(args.data.read_bytes()).hexdigest()
    rows = load_rows(args.data, args.split)
    products = [canonical(r["prod_smiles"]) for r in rows]
    pool = [p for p in products if p is not None]
    end = len(rows) if args.count is None else min(len(rows), args.start + args.count)
    rng = random.Random(args.seed)

    counts: Counter = Counter()
    skipped: Counter = Counter()
    start = time.time()
    with args.rows.open("w", encoding="utf-8") as out:

        def record(lane: str, index: int, smirks: str, smiles: list[str]) -> None:
            rxn = AllChem.ReactionFromSmarts(smirks)
            rxn.Initialize()
            if rxn.GetNumReactantTemplates() != len(smiles):
                skipped[f"{lane}:slot_count"] += 1
                return
            want = rdkit_products(rxn, smiles)
            status, reason, got = chematic_products(smirks, smiles)
            outcome = classify(want, got)
            if outcome == "differ" and len(smiles) > 1 and rdkit_order_dependent(rxn, smiles, want, got):
                outcome = "rdkit_reactant_order_dependent"
            counts[f"{lane}:{outcome}"] += 1
            if outcome != "exact":
                out.write(json.dumps({
                    "lane": lane, "row": index, "smirks": smirks, "reactants": smiles,
                    "outcome": outcome, "chematic_status": status, "reason": reason,
                    "rdkit": sorted(".".join(k) for k in want),
                    "chematic": sorted(".".join(k) for k in (got or [])),
                }) + "\n")

        for index in range(args.start, end):
            row = rows[index]
            smirks = row["reaction_smarts"]
            cross = [pool[rng.randrange(len(pool))] for _ in range(args.cross)]
            if products[index] is None:
                skipped["unparsable_product"] += 1
                continue
            if "retro_self" in lanes:
                record("retro_self", index, smirks, [products[index]])
            if "retro_cross" in lanes:
                for other in cross:
                    record("retro_cross", index, smirks, [other])
            if "forward_self" in lanes:
                reactants = [canonical(s) for s in row["reactants_can"].split(".")]
                if any(r is None for r in reactants):
                    skipped["forward_self:unparsable_reactant"] += 1
                elif len(reactants) > 4:
                    skipped["forward_self:too_many_reactants"] += 1
                else:
                    forward = reverse_template(smirks)
                    for order in sorted(set(itertools.permutations(reactants))):
                        record("forward_self", index, forward, list(order))

    summary = {
        "schema": "uspto-template-rdkit-parity/v1",
        "data": {"file": args.data.name, "sha256": data_sha256},
        "split": args.split, "start": args.start, "end": end,
        "cross": args.cross, "seed": args.seed, "lanes": sorted(lanes),
        "rdkit": rdBase.rdkitVersion, "chematic": chematic.__version__,
        "elapsed_seconds": round(time.time() - start, 1),
        "counts": dict(sorted(counts.items())),
        "skipped": dict(sorted(skipped.items())),
        "non_exact": sum(v for k, v in counts.items() if not k.endswith(":exact")),
        "rdkit_defects": sum(v for k, v in counts.items() if k.endswith(":rdkit_reactant_order_dependent")),
        "failing": sum(v for k, v in counts.items()
                       if k.endswith(":differ") or k.endswith(":chematic_refused")),
    }
    args.output.write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
