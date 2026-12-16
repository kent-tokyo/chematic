#!/usr/bin/env python3
"""Select CCD components, build truth, run every tool on every path, grade.

Usage (pilot, PROTOCOL: CCD 2018, 500 molecules, may be inspected):

    python run_truth.py --components components.cif.gz --since 2018-01-01 \
        --until 2018-12-31 --limit 500 --tools chematic rdkit openbabel cdk \
        --out results/pilot

Hard cases (PROTOCOL amendment 4, CIP Validation Suite v1.0):

    python run_truth.py --cipvs suite_dir --tools ... --out results/hard

Writes ``selection.json`` (ids, exclusion counts), ``items.jsonl`` (one row
per tool x molecule x order x path) and ``summary.md``.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import adapters
import runner
from referee import ccd


def select(path, since, until, limit, exclude_ids, min_heavy=6, max_heavy=100,
           per_category=0):
    excluded = collections.Counter()
    cands = []
    for name, lines in ccd.iter_blocks(path):
        date = next((ln.split(None, 1)[1].strip().strip("'\"") for ln in lines
                     if ln.startswith("_chem_comp.pdbx_initial_date")), "")
        if not (since <= date <= until):
            continue
        block = ccd.parse_block(lines)
        it = block["items"]
        if it.get("_chem_comp.pdbx_release_status") != "REL":
            excluded["status"] += 1
            continue
        if it.get("_chem_comp.type", "").upper() != "NON-POLYMER":
            excluded["type"] += 1
            continue
        if name in exclude_ids:
            excluded["earlier_manifest"] += 1
            continue
        try:
            truth, info = ccd.build(block)
        except Exception as exc:  # noqa: BLE001
            excluded[f"build_error:{type(exc).__name__}"] += 1
            continue
        if truth is None:
            excluded[info["excluded"]] += 1
            continue
        n = len(truth.atoms)
        if not (min_heavy <= n <= max_heavy):
            excluded["size"] += 1
            continue
        if _fragments(truth) != 1:
            excluded["fragments"] += 1
            continue
        coords = truth.coords
        cands.append((hashlib.sha256(name.encode()).hexdigest(), name, truth, coords, info))
    cands.sort(key=lambda x: x[0])
    if per_category:
        return _by_category(cands, per_category, excluded)
    stereo = [c for c in cands if c[2].tetra or any(v for v in c[2].db.values())]
    need_stereo = (limit + 1) // 2
    chosen_ids = {c[1] for c in stereo[:need_stereo]}
    for c in cands:
        if len(chosen_ids) >= limit:
            break
        chosen_ids.add(c[1])
    chosen = [c for c in cands if c[1] in chosen_ids]
    return chosen, excluded, len(cands)


def _by_category(cands, per_category, excluded):
    """Hard cases from CCD (amendment 6): the first ``per_category``
    components of each category in hash order; info records the category."""
    from referee import categories

    taken = collections.Counter()
    chosen = []
    for c in cands:
        name = categories.category(c[2])
        if name is None or taken[name] >= per_category:
            continue
        taken[name] += 1
        c[4]["category"] = name
        chosen.append(c)
    for name, _ in categories.ORDER:
        excluded[f"category_found:{name}"] = taken[name]
    return chosen, excluded, len(cands)


def select_cipvs(directory):
    from referee import cipvs

    chosen, excluded = [], collections.Counter()
    for name, truth, info in cipvs.load(directory):
        if truth is None:
            excluded[info["excluded"]] += 1
            continue
        chosen.append((name, name, truth, truth.coords, info))
    return chosen, excluded, len(chosen)


def _fragments(mol):
    adj = mol.adjacency()
    seen, parts = set(), 0
    for s in range(len(mol.atoms)):
        if s in seen:
            continue
        parts += 1
        stack = [s]
        while stack:
            a = stack.pop()
            if a in seen:
                continue
            seen.add(a)
            stack.extend(adj[a])
    return parts


def truth_smiles(truth):
    from referee import smiles as RS
    try:
        return RS.write(truth)
    except Exception as exc:  # noqa: BLE001
        return f"unwritable: {exc}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--components", help="CCD components.cif(.gz)")
    ap.add_argument("--cipvs", help="directory with the CIP Validation Suite files (hard cases)")
    ap.add_argument("--since", default="")
    ap.add_argument("--until", default="")
    ap.add_argument("--limit", type=int, default=500)
    ap.add_argument("--tools", nargs="+", default=["chematic", "rdkit", "openbabel", "cdk"])
    ap.add_argument("--exclude-manifest", action="append", default=[])
    ap.add_argument("--per-category", type=int, default=0,
                    help="hard cases from CCD (amendment 6): this many per category")
    ap.add_argument("--out", required=True)
    ap.add_argument("--print-failures", type=int, default=0,
                    help="print up to N non-correct items to stdout (pilot only)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    exclude_ids = set()
    for p in args.exclude_manifest:
        with open(p) as fh:
            exclude_ids |= {r["comp_id"] for r in json.load(fh)["rows"]}
    t0 = time.time()
    if args.cipvs:
        chosen, excluded, survivors = select_cipvs(args.cipvs)
        args.since, args.until = "CIP Validation Suite", "v1.0"
    elif args.components and args.since and args.until:
        chosen, excluded, survivors = select(args.components, args.since, args.until, args.limit,
                                             exclude_ids, per_category=args.per_category)
    else:
        ap.error("give --cipvs, or --components with --since and --until")
    tools = {}
    for name in args.tools:
        tools[name] = adapters.ADAPTERS[name]()
    sel = {"since": args.since, "until": args.until, "limit": args.limit, "survivors": survivors,
           "excluded": dict(excluded), "chosen": [c[1] for c in chosen],
           "categories": {c[1]: c[4]["category"] for c in chosen if "category" in c[4]},
           "with_stereo": sum(1 for c in chosen if c[2].tetra or any(v for v in c[2].db.values())),
           "versions": {n: t.version for n, t in tools.items()},
           "selection_seconds": round(time.time() - t0, 1)}
    with open(os.path.join(args.out, "selection.json"), "w") as fh:
        json.dump(sel, fh, indent=1)
    print(json.dumps({k: v for k, v in sel.items() if k != "chosen"}))
    stats = collections.defaultdict(collections.Counter)
    per_path = collections.defaultdict(collections.Counter)
    per_cat = collections.defaultdict(collections.Counter)
    printed = 0
    shown = set()
    with open(os.path.join(args.out, "items.jsonl"), "w") as fh:
        for _, name, truth, coords, _info in chosen:
            try:
                inputs, notes = runner.make_inputs(name, truth, coords)
            except Exception as exc:  # noqa: BLE001
                fh.write(json.dumps({"comp_id": name, "input_error": str(exc)[:200]}) + "\n")
                continue
            if notes:
                fh.write(json.dumps({"comp_id": name, "input_notes": notes}) + "\n")
            for order, inp in inputs.items():
                for src, dst in runner.PATHS:
                    for tn, ad in tools.items():
                        if not ad.supports("mol" if src == "mol3d" else src, dst):
                            continue
                        try:
                            r = runner.grade_path(ad, truth, inp, src, dst)
                        except Exception as exc:  # noqa: BLE001
                            r = {"outcome": "grader_error", "error": str(exc)[:200]}
                        row = {"comp_id": name, "tool": tn, "order": order, "path": f"{src}->{dst}", **r}
                        if "category" in _info:
                            row["category"] = _info["category"]
                        fh.write(json.dumps(row) + "\n")
                        stats[tn][r["outcome"]] += 1
                        per_path[(tn, f"{src}->{dst}")][r["outcome"]] += 1
                        if "category" in _info:
                            per_cat[(tn, _info["category"])][r["outcome"]] += 1
                        sig = (tn, name, r["outcome"])
                        if r["outcome"] not in ("correct", "excluded_input") \
                                and printed < args.print_failures and sig not in shown:
                            shown.add(sig)
                            printed += 1
                            show = dict(row)
                            show["output"] = str(row.get("output", ""))[:8000]
                            show["truth"] = truth_smiles(truth)
                            show["input"] = str(inp.get(src, ""))[:8000]
                            print("ITEM", json.dumps(show))
    head = (f"Window {args.since}..{args.until}, {len(chosen)} molecules "
            f"({sel['with_stereo']} with stereo), survivors {survivors}.")
    lines = ["# Isomer truth run", "", head, "",
             "| tool | items | correct | accuracy | flip | loss | false | constitution | failed | other |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for tn, c in stats.items():
        n = sum(c.values()) - c["excluded_input"]
        other = n - sum(c[k] for k in ("correct", "stereo_flip", "stereo_loss", "false_assignment",
                                         "constitution_change", "failed"))
        lines.append(f"| {tn} | {n} | {c['correct']} | {100 * c['correct'] / max(n, 1):.2f}% | "
                     f"{c['stereo_flip']} | {c['stereo_loss']} | {c['false_assignment']} | "
                     f"{c['constitution_change']} | {c['failed']} | {other} |")
    lines += ["", "## Per path", "", "| tool | path | items | correct | non-correct |", "|---|---|---|---|---|"]
    for (tn, path), c in sorted(per_path.items()):
        n = sum(c.values()) - c["excluded_input"]
        bad = ", ".join(f"{k} {v}" for k, v in c.items() if k not in ("correct", "excluded_input"))
        lines.append(f"| {tn} | {path} | {n} | {c['correct']} | {bad} |")
    if per_cat:
        lines += ["", "## Per category", "",
                  "| tool | category | items | correct | flip | loss | false |", "|---|---|---|---|---|---|---|"]
        for (tn, cat), c in sorted(per_cat.items()):
            n = sum(c.values()) - c["excluded_input"]
            lines.append(f"| {tn} | {cat} | {n} | {c['correct']} | {c['stereo_flip']} | "
                         f"{c['stereo_loss']} | {c['false_assignment']} |")
    with open(os.path.join(args.out, "summary.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
