#!/usr/bin/env python3
"""Reaction depiction consistency and 2D quality: chematic vs RDKit vs Indigo.

For every atom-mapped reaction the *main product* (most mapped atoms) and
its *main reactant* (the reactant that gives it the most mapped atoms) are
taken from each engine's reaction coordinates:

* chematic: ``chematic.reaction_coords`` (what ``reaction_svg`` draws);
* RDKit: ``rdChemReactions.Compute2DCoordsForReaction`` (what ``DrawReaction``
  draws), and, as RDKit's best manual alternative, the product redrawn with
  ``GenerateDepictionMatching2DStructure`` on the main reactant through the
  kept atoms (``rdkit_matched``);
* Indigo: ``IndigoObject.layout()`` on the reaction.

The *kept atoms* are the largest set of product atoms mapped into the main
reactant and connected by bonds the reactant has too (the part of the
molecule the reaction leaves in place). Per reaction and engine:

* ``shift``: RMS distance, in median bond lengths, between the kept atoms
  in the product and the same atoms in the reactant, after moving both
  centroids to the origin (no turning: how far the reader's eye has to
  re-orient). ``consistent`` = shift < 0.1.
* ``shift_turned``: the same after the best rotation (mirror allowed):
  what is left once orientation is ignored (zigzag phase, conformation).
* ``clashes``, ``crossings``, ``bond_dev`` of the product drawing, as in
  ``layout_2d_quality_vs_rdkit.py``.

Rows where an engine refuses or errors are counted, not dropped silently.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import statistics
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdChemReactions, rdDepictor

RDLogger.DisableLog("rdApp.*")
CONSISTENT = 0.1


def unit(points, bonds):
    lengths = [math.dist(points[a], points[b]) for a, b in bonds]
    return statistics.median(lengths) if lengths else 1.0


def quality(points, bonds):
    u = unit(points, bonds) or 1.0
    pts = [(x / u, y / u) for x, y in points]
    bonded = {frozenset(b) for b in bonds}
    clashes = sum(
        1
        for i in range(len(pts))
        for j in range(i + 1, len(pts))
        if frozenset((i, j)) not in bonded and math.dist(pts[i], pts[j]) < 0.4
    )

    def orient(a, b, c):
        v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        return 0 if abs(v) < 1e-9 else (1 if v > 0 else -1)

    crossings = 0
    for k, (a, b) in enumerate(bonds):
        for c, d in bonds[k + 1:]:
            if len({a, b, c, d}) < 4:
                continue
            p, q, r, s = pts[a], pts[b], pts[c], pts[d]
            if orient(p, q, r) * orient(p, q, s) < 0 and orient(r, s, p) * orient(r, s, q) < 0:
                crossings += 1
    dev = max((abs(math.dist(pts[a], pts[b]) - 1.0) for a, b in bonds), default=0.0)
    return {"clashes": clashes, "crossings": crossings, "bond_dev": dev}


def centred(pts):
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)
    return [(x - cx, y - cy) for x, y in pts]


def shifts(prod_pts, react_pts):
    """(shift, shift_turned) of paired points, in the caller's units."""
    p, q = centred(prod_pts), centred(react_pts)
    n = len(p)
    plain = math.sqrt(sum(math.dist(a, b) ** 2 for a, b in zip(p, q)) / n)
    best = plain
    for mirror in (False, True):
        pm = [(-x, y) if mirror else (x, y) for x, y in p]
        h = sum(a[0] * b[0] + a[1] * b[1] for a, b in zip(pm, q))
        k = sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(pm, q))
        norm = math.hypot(h, k)
        if norm < 1e-12:
            continue
        c, s = h / norm, k / norm
        turned = [(c * x - s * y, s * x + c * y) for x, y in pm]
        best = min(best, math.sqrt(sum(math.dist(a, b) ** 2 for a, b in zip(turned, q)) / n))
    return plain, best


def kept_core(prod, react, pairs):
    """Largest connected set of (product atom, reactant atom) joined by bonds both have."""
    to_r = dict(pairs)
    seen, best = set(), []
    for start in sorted(to_r):
        if start in seen:
            continue
        seen.add(start)
        part, k = [start], 0
        while k < len(part):
            a = part[k]
            k += 1
            for nb in prod.GetAtomWithIdx(a).GetNeighbors():
                b = nb.GetIdx()
                if b in to_r and b not in seen and react.GetBondBetweenAtoms(to_r[a], to_r[b]) is not None:
                    seen.add(b)
                    part.append(b)
        if len(part) > len(best):
            best = part
    return [(a, to_r[a]) for a in sorted(best)]


def main_pair(rxn):
    """(product index, reactant index, kept pairs) for an RDKit reaction."""
    owner = {}
    for r, m in enumerate(rxn.GetReactants()):
        for a in m.GetAtoms():
            if a.GetAtomMapNum():
                owner.setdefault(a.GetAtomMapNum(), (r, a.GetIdx()))
    best = None
    for p, m in enumerate(rxn.GetProducts()):
        by_r = {}
        for a in m.GetAtoms():
            hit = owner.get(a.GetAtomMapNum())
            if a.GetAtomMapNum() and hit:
                by_r.setdefault(hit[0], []).append((a.GetIdx(), hit[1]))
        for r, pairs in by_r.items():
            key = (len(pairs), -p, -r)
            if best is None or key > best[0]:
                best = (key, p, r, pairs)
    if best is None:
        return None
    _, p, r, pairs = best
    core = kept_core(rxn.GetProducts()[p], rxn.GetReactants()[r], pairs)
    return (p, r, core) if len(core) >= 3 else None


def bonds_of(m):
    return [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]


def score(prod_pts, react_pts, core, prod_bonds):
    u = unit(prod_pts, prod_bonds) or 1.0
    plain, turned = shifts([prod_pts[a] for a, _ in core], [react_pts[b] for _, b in core])
    out = {"shift": plain / u, "shift_turned": turned / u}
    out.update(quality(prod_pts, prod_bonds))
    return out


def conf_pts(m):
    c = m.GetConformer()
    return [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())]


def evaluate(smiles):
    rxn = AllChem.ReactionFromSmarts(smiles, useSmiles=True)
    for m in list(rxn.GetReactants()) + list(rxn.GetProducts()):
        m.UpdatePropertyCache(strict=False)
    picked = main_pair(rxn)
    if picked is None:
        return None
    p, r, core = picked
    prod, react = rxn.GetProducts()[p], rxn.GetReactants()[r]
    pb = bonds_of(prod)
    row = {"smiles": smiles, "kept": len(core)}

    try:
        c = chematic.reaction_coords(smiles)
        cp, cr = c["products"][p], c["reactants"][r]
        if len(cp) != prod.GetNumAtoms() or len(cr) != react.GetNumAtoms():
            row["chematic"] = {"error": "atom count"}
        else:
            row["chematic"] = score(cp, cr, core, pb)
    except Exception as e:  # noqa: BLE001 - counted per engine
        row["chematic"] = {"error": type(e).__name__}

    try:
        rd = AllChem.ReactionFromSmarts(smiles, useSmiles=True)
        rdChemReactions.Compute2DCoordsForReaction(rd)
        row["rdkit"] = score(conf_pts(rd.GetProducts()[p]), conf_pts(rd.GetReactants()[r]), core, pb)
        # RDKit's best manual alternative: product matched onto the reactant.
        ref = Chem.Mol(rd.GetReactants()[r])
        mp = Chem.Mol(rd.GetProducts()[p])
        rdDepictor.GenerateDepictionMatching2DStructure(mp, ref, atomMap=[(b, a) for a, b in core])
        row["rdkit_matched"] = score(conf_pts(mp), conf_pts(ref), core, pb)
    except Exception as e:  # noqa: BLE001
        row.setdefault("rdkit", {"error": type(e).__name__})
        row["rdkit_matched"] = {"error": type(e).__name__}

    try:
        from indigo import Indigo

        ind = evaluate.indigo = getattr(evaluate, "indigo", None) or Indigo()
        ir = ind.loadReaction(smiles)
        ir.layout()
        mols_r = list(ir.iterateReactants())
        mols_p = list(ir.iterateProducts())
        ip, irr = mols_p[p], mols_r[r]
        if ip.countAtoms() != prod.GetNumAtoms() or irr.countAtoms() != react.GetNumAtoms():
            row["indigo"] = {"error": "atom count"}
        else:
            pts = lambda m: [tuple(a.xyz()[:2]) for a in m.iterateAtoms()]  # noqa: E731
            row["indigo"] = score(pts(ip), pts(irr), core, pb)
    except Exception as e:  # noqa: BLE001
        row["indigo"] = {"error": type(e).__name__}
    return row


ENGINES = ("chematic", "rdkit", "rdkit_matched", "indigo")


def tally(rows):
    out = {"reactions": len(rows)}
    for e in ENGINES:
        ok = [r[e] for r in rows if e in r and "error" not in r[e]]
        if not ok:
            out[e] = {"scored": 0, "errors": len(rows)}
            continue
        sh = sorted(x["shift"] for x in ok)
        out[e] = {
            "scored": len(ok),
            "errors": len(rows) - len(ok),
            "consistent": sum(x["shift"] < CONSISTENT for x in ok),
            "median_shift": round(statistics.median(sh), 4),
            "p90_shift": round(sh[int(0.9 * (len(sh) - 1))], 4),
            "median_shift_turned": round(statistics.median(x["shift_turned"] for x in ok), 4),
            "product_with_clash": sum(x["clashes"] > 0 for x in ok),
            "product_with_crossing": sum(x["crossings"] > 0 for x in ok),
            "product_bond_dev_over_0.2": sum(x["bond_dev"] > 0.2 for x in ok),
            "product_clean": sum(x["clashes"] == 0 and x["crossings"] == 0 for x in ok),
        }
    return out


def read_reactions(args):
    if args.uspto_csv:
        import csv

        with gzip.open(args.uspto_csv, "rt") as f:
            for row in csv.DictReader(f):
                if row.get("split") == args.split:
                    yield row[args.column]
    else:
        for line in Path(args.reactions).read_text().splitlines():
            if line.strip():
                yield line.split()[0]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--reactions", type=Path, help="one mapped reaction SMILES per line")
    src.add_argument("--uspto-csv", type=Path, help="USPTO_50k_MHN_prepro.csv.gz")
    ap.add_argument("--split", default="test")
    ap.add_argument("--column", default="reactants>reagents>production")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--rows-output", type=Path, required=True)
    args = ap.parse_args()

    rows, skipped = [], 0
    for i, smi in enumerate(read_reactions(args)):
        if args.limit and i >= args.limit:
            break
        try:
            row = evaluate(smi)
        except Exception:  # noqa: BLE001 - unreadable by RDKit
            row = None
        if row is None:
            skipped += 1
            continue
        row["row"] = i
        rows.append(row)
    args.rows_output.write_text("".join(json.dumps(r) + "\n" for r in rows))
    import indigo

    report = {
        "schema": "reaction-depiction-quality/v1",
        "chematic": chematic.__version__,
        "rdkit": rdBase.rdkitVersion,
        "indigo": getattr(indigo, "__version__", None) or evaluate.indigo.version(),
        "skipped_without_kept_core": skipped,
        "consistent_threshold": CONSISTENT,
        "all": tally(rows),
    }
    args.output.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
