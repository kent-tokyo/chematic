#!/usr/bin/env python3
"""Apply the pass rule of benchmarks/2026-12-09-3d-pdb-holdout-v4/PROTOCOL.md.

Input: bench_3d_pdb_recent.py shard outputs for every seed (any order).
Output: per-seed top-1/top-5/top-10 counts (conformer <= 1 Å from the crystal
pose among the first k), the same-recipe parity of chematic and RDKit with
the distance-dependent dielectric, and the three pass conditions.

Usage: judge_3d_pdb_holdout_v4.py SHARD.json... --json OUT.json --markdown OUT.md
"""
import argparse
import json
from pathlib import Path

SAME_RECIPE = ("chematic-compact10-distance", "rdkit-v3-postmin10-distance")
CONSTANT_RDKIT = ("rdkit-v3", "rdkit-v3-prune10", "rdkit-v3-postmin10")
KS = (1, 5, 10)


def first_k(arm, k):
    """Best RMSD among the first k conformers; RDKit arms: better of the
    returned order and lowest-energy-first."""
    rms = arm["rms_optimized"]
    best = min(rms[:k])
    if arm.get("energy") and len(arm["energy"]) == len(rms):
        order = sorted(range(len(rms)), key=lambda i: float("inf") if arm["energy"][i] is None else arm["energy"][i])
        best = min(best, min(rms[i] for i in order[:k]))
    return best


def judge_seed(rows, arms):
    common = [r for r in rows if all(r["arms"].get(a, {}).get("outcome") == "ok" for a in arms)]
    out = {"molecules": len(rows), "common": len(common), "arms": {}}
    for a in arms:
        returned_only = a.startswith("chematic")
        counts = {}
        for k in KS:
            if returned_only:
                vals = [min(r["arms"][a]["rms_optimized"][:k]) for r in common]
            else:
                vals = [first_k(r["arms"][a], k) for r in common]
            counts[f"top{k}"] = sum(v <= 1.0 for v in vals)
        outcomes = {}
        for r in rows:
            o = r["arms"].get(a, {}).get("outcome")
            outcomes[o] = outcomes.get(o, 0) + 1
        counts["outcomes"] = outcomes
        out["arms"][a] = counts
    c, d = SAME_RECIPE
    same = 0
    for r in common:
        x, y = r["arms"][c]["rms_optimized"], r["arms"][d]["rms_optimized"]
        if len(x) == len(y) and abs(x[0] - y[0]) <= 0.01 and abs(min(x) - min(y)) <= 0.01:
            same += 1
    out["same_recipe_identical"] = same
    out["timeouts"] = {a: v["outcomes"].get("timeout", 0) for a, v in out["arms"].items()}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--json", required=True)
    ap.add_argument("--markdown", required=True)
    args = ap.parse_args()
    by_seed = {}
    for p in args.inputs:
        data = json.loads(Path(p).read_text())
        by_seed.setdefault(data["seed"], []).extend(data["rows"])
    arms = sorted({a for rows in by_seed.values() for r in rows for a in r["arms"]})
    seeds = {str(s): judge_seed(rows, arms) for s, rows in sorted(by_seed.items())}

    c, d = SAME_RECIPE
    parity = all(s["same_recipe_identical"] >= 0.98 * s["common"] for s in seeds.values())
    advantage_each = all(
        s["arms"][c][f"top{k}"] >= max(s["arms"][a][f"top{k}"] for a in CONSTANT_RDKIT)
        for s in seeds.values() for k in (1, 5))
    totals = {a: {f"top{k}": sum(s["arms"][a][f"top{k}"] for s in seeds.values()) for k in KS} for a in arms}
    strictly = any(totals[c][f"top{k}"] > max(totals[a][f"top{k}"] for a in CONSTANT_RDKIT) for k in (1, 5))
    rdkit_timeout_free = {s: {r["name"] for r in by_seed[int(s)] if r["arms"]["rdkit-v3"].get("outcome") == "ok"}
                          for s in seeds}
    no_timeouts = all(
        r["arms"][a].get("outcome") != "timeout"
        for s, rows in by_seed.items() for r in rows if r["name"] in rdkit_timeout_free[str(s)]
        for a in arms if a.startswith("chematic"))
    verdict = {
        "1_same_recipe_parity": parity,
        "2_distance_recipe_beats_constant_rdkit": advantage_each and strictly,
        "3_no_chematic_timeouts": no_timeouts,
    }
    result = {"protocol": "benchmarks/2026-12-09-3d-pdb-holdout-v4/PROTOCOL.md", "seeds": seeds,
              "totals": totals, "verdict": verdict, "pass": all(verdict.values())}
    Path(args.json).write_text(json.dumps(result, indent=1))

    lines = ["| Arm | " + " | ".join(f"seed {s} top-1/5/10" for s in seeds) + " | total top-1/5/10 |",
             "|---|" + "---:|" * (len(seeds) + 1)]
    for a in arms:
        cells = [f"{v['arms'][a]['top1']} / {v['arms'][a]['top5']} / {v['arms'][a]['top10']}" for v in seeds.values()]
        t = totals[a]
        lines.append(f"| `{a}` | " + " | ".join(cells) + f" | {t['top1']} / {t['top5']} / {t['top10']} |")
    lines += ["", "Scored in every arm: " + ", ".join(f"seed {s}: {v['common']}/{v['molecules']}" for s, v in seeds.items()),
              "Same recipe identical (top-1 and best RMSD within 0.01 Å): "
              + ", ".join(f"seed {s}: {v['same_recipe_identical']}/{v['common']}" for s, v in seeds.items()),
              "", "Verdict: " + ", ".join(f"{k} = {'met' if v else 'NOT met'}" for k, v in verdict.items())]
    Path(args.markdown).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
