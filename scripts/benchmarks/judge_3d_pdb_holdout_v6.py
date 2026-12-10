#!/usr/bin/env python3
"""Apply the pass rule of benchmarks/2026-12-10-3d-pdb-holdout-v6/PROTOCOL.md.

Input: bench_3d_pdb_recent.py shard outputs for every seed (any order).
Output: per-seed top-1/top-5/top-10 counts (conformer <= 1 Å from the crystal
pose among the first k) and the three pass conditions. Every arm is counted
in one order at a time: chematic arms as returned; RDKit arms as returned and
lowest-energy-first, each order counted separately, and the rule uses the
better of the two counts. The v4 per-ligand "better of two orders" count
(close to two guesses) is reported alongside for comparison.

Usage: judge_3d_pdb_holdout_v6.py SHARD.json... --json OUT.json --markdown OUT.md
"""
import argparse
import json
from pathlib import Path

CANDIDATE = "chematic-compact10-distance-basin"
ENERGY_FIRST = "chematic-compact10-distance"
RDKIT = ("rdkit-v3", "rdkit-v3-prune10", "rdkit-v3-postmin10", "rdkit-v3-postmin10-distance")
KS = (1, 5, 10)


def orders(arm):
    """Returned order, and lowest-energy-first when energies are present."""
    rms = arm["rms_optimized"]
    out = {"returned": list(range(len(rms)))}
    if arm.get("energy") and len(arm["energy"]) == len(rms):
        out["energy"] = sorted(range(len(rms)),
                               key=lambda i: float("inf") if arm["energy"][i] is None else arm["energy"][i])
    return out


def judge_seed(rows, arms):
    common = [r for r in rows if all(r["arms"].get(a, {}).get("outcome") == "ok" for a in arms)]
    out = {"molecules": len(rows), "common": len(common), "arms": {}}
    for a in arms:
        returned_only = a.startswith("chematic")
        counts = {"by_order": {}}
        for k in KS:
            per_order = {}
            for name in ("returned", "energy"):
                if returned_only and name != "returned":
                    continue
                vals = [min(r["arms"][a]["rms_optimized"][i] for i in orders(r["arms"][a]).get(name, [])[:k] or [99])
                        for r in common]
                per_order[name] = sum(v <= 1.0 for v in vals)
            counts["by_order"][f"top{k}"] = per_order
            counts[f"top{k}"] = max(per_order.values())
            either = [min(min(r["arms"][a]["rms_optimized"][i] for i in o[:k]) for o in orders(r["arms"][a]).values())
                      for r in common]
            counts[f"either_order_top{k}"] = sum(v <= 1.0 for v in either)
        outcomes = {}
        for r in rows:
            o = r["arms"].get(a, {}).get("outcome")
            outcomes[o] = outcomes.get(o, 0) + 1
        counts["outcomes"] = outcomes
        out["arms"][a] = counts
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

    c = CANDIDATE
    totals = {a: {f"top{k}": sum(s["arms"][a][f"top{k}"] for s in seeds.values()) for k in KS} for a in arms}
    refs = (ENERGY_FIRST,) + RDKIT
    rdkit_timeout_free = {s: {r["name"] for r in by_seed[int(s)] if r["arms"]["rdkit-v3"].get("outcome") == "ok"}
                          for s in seeds}
    no_timeouts = all(
        r["arms"][a].get("outcome") != "timeout"
        for s, rows in by_seed.items() for r in rows if r["name"] in rdkit_timeout_free[str(s)]
        for a in arms if a.startswith("chematic"))
    verdict = {
        "1_top5_total_at_least_energy_first_and_every_rdkit": totals[c]["top5"] >= max(totals[a]["top5"] for a in refs),
        "2_top10_total_at_least_energy_first_and_every_rdkit": totals[c]["top10"] >= max(totals[a]["top10"] for a in refs),
        "3_top1_total_at_least_energy_first": totals[c]["top1"] >= totals[ENERGY_FIRST]["top1"],
        "4_no_chematic_timeouts": no_timeouts,
    }
    secondary = {
        "top1_total_above_every_rdkit": totals[c]["top1"] > max(totals[a]["top1"] for a in RDKIT),
        "top1_total_above_energy_first": totals[c]["top1"] > totals[ENERGY_FIRST]["top1"],
    }
    result = {"protocol": "benchmarks/2026-12-10-3d-pdb-holdout-v6/PROTOCOL.md", "seeds": seeds,
              "totals": totals, "verdict": verdict, "secondary": secondary, "pass": all(verdict.values())}
    Path(args.json).write_text(json.dumps(result, indent=1))

    lines = ["| Arm | " + " | ".join(f"seed {s} top-1/5/10" for s in seeds) + " | total top-1/5/10 |",
             "|---|" + "---:|" * (len(seeds) + 1)]
    for a in arms:
        cells = [f"{v['arms'][a]['top1']} / {v['arms'][a]['top5']} / {v['arms'][a]['top10']}" for v in seeds.values()]
        t = totals[a]
        lines.append(f"| `{a}` | " + " | ".join(cells) + f" | {t['top1']} / {t['top5']} / {t['top10']} |")
    lines += ["", "RDKit arms: better of the two single-order counts. Per-ligand either-order (v4 rule) top-1: "
              + ", ".join(f"`{a}` {sum(v['arms'][a]['either_order_top1'] for v in seeds.values())}"
                          for a in arms if a.startswith("rdkit")),
              "", "Scored in every arm: " + ", ".join(f"seed {s}: {v['common']}/{v['molecules']}" for s, v in seeds.items()),
              "", "Verdict: " + ", ".join(f"{k} = {'met' if v else 'NOT met'}" for k, v in verdict.items()),
              "", "Secondary (reported, not judged): " + ", ".join(f"{k} = {'yes' if v else 'no'}" for k, v in secondary.items())]
    Path(args.markdown).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
