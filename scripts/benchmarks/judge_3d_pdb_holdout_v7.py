#!/usr/bin/env python3
"""Apply the pass rule of benchmarks/2026-12-16-3d-pdb-holdout-v7/PROTOCOL.md.

Inputs: bench_3d_pdb_recent.py shard outputs for every seed (any order) and
the rdkit_3d_platform_parity.py results per platform (``--parity os=PATH``).
Top-k counts (a conformer <= 1 Å from the crystal pose among the first k) are
computed as in the v6 judge: chematic arms in returned order, RDKit arms in
returned and lowest-energy-first order, the better single-order count used.

Usage: judge_3d_pdb_holdout_v7.py SHARD.json... --parity linux=P.json
       --parity windows=P.json [--parity macos=P.json] --json OUT --markdown OUT
"""
import argparse
import json
from pathlib import Path

from judge_3d_pdb_holdout_v6 import KS, judge_seed

CANDIDATE = "chematic-compact10-distance"
RDKIT_DEFAULT_RECIPES = ("rdkit-v3", "rdkit-v3-prune10", "rdkit-v3-postmin10")
RDKIT_SAME_RECIPE = "rdkit-v3-postmin10-distance"
RDKIT = RDKIT_DEFAULT_RECIPES + (RDKIT_SAME_RECIPE,)
JUDGED_PLATFORMS = ("linux", "windows")
PARITY_LANES = ("etkdg", "mmff_energy", "mmff_optimize")


def parity_summary(path):
    data = json.loads(Path(path).read_text())
    lanes = {name: {k: data["lanes"][name][k] for k in ("compared", "matched", "max_delta")}
             for name in ("bounds",) + PARITY_LANES}
    return {"platform": data["platform"], "rdkit": data["rdkit"], "chematic": data["chematic"],
            "molecules": data["molecules"], "excluded": len(data["excluded"]), "lanes": lanes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--parity", action="append", default=[], help="os=path of a parity result")
    ap.add_argument("--json", required=True)
    ap.add_argument("--markdown", required=True)
    args = ap.parse_args()

    parity = {}
    for entry in args.parity:
        name, path = entry.split("=", 1)
        parity[name] = parity_summary(path)

    by_seed = {}
    for p in args.inputs:
        data = json.loads(Path(p).read_text())
        by_seed.setdefault(data["seed"], []).extend(data["rows"])
    arms = sorted({a for rows in by_seed.values() for r in rows for a in r["arms"]})
    seeds = {str(s): judge_seed(rows, arms) for s, rows in sorted(by_seed.items())}
    totals = {a: {f"top{k}": sum(s["arms"][a][f"top{k}"] for s in seeds.values()) for k in KS} for a in arms}
    c = totals[CANDIDATE]
    rdkit_ok = {s: {r["name"] for r in rows if r["arms"]["rdkit-v3"].get("outcome") == "ok"}
                for s, rows in by_seed.items()}
    no_timeouts = all(r["arms"][a].get("outcome") != "timeout"
                      for s, rows in by_seed.items() for r in rows if r["name"] in rdkit_ok[s]
                      for a in arms if a.startswith("chematic"))

    def parity_ok(name):
        p = parity.get(name)
        return bool(p) and all(p["lanes"][lane]["compared"] > 0
                               and p["lanes"][lane]["matched"] == p["lanes"][lane]["compared"]
                               for lane in PARITY_LANES)

    verdict = {
        "1_parity_linux_windows_every_lane": all(parity_ok(n) for n in JUDGED_PLATFORMS),
        "2_top5_total_at_least_every_rdkit": c["top5"] >= max(totals[a]["top5"] for a in RDKIT),
        "3_top10_total_at_least_every_rdkit": c["top10"] >= max(totals[a]["top10"] for a in RDKIT),
        "4_top1_total_above_every_rdkit_default_recipe": c["top1"] > max(totals[a]["top1"] for a in RDKIT_DEFAULT_RECIPES),
        "5_top1_total_at_least_rdkit_same_recipe": c["top1"] >= totals[RDKIT_SAME_RECIPE]["top1"],
        "6_no_chematic_timeouts": no_timeouts,
    }
    secondary = {
        "parity_macos_every_lane": parity_ok("macos") if "macos" in parity else None,
        "top1_total_above_rdkit_same_recipe": c["top1"] > totals[RDKIT_SAME_RECIPE]["top1"],
        "top5_total_above_every_rdkit": c["top5"] > max(totals[a]["top5"] for a in RDKIT),
    }
    result = {"protocol": "benchmarks/2026-12-16-3d-pdb-holdout-v7/PROTOCOL.md", "parity": parity,
              "seeds": seeds, "totals": totals, "verdict": verdict, "secondary": secondary,
              "pass": all(verdict.values())}
    Path(args.json).write_text(json.dumps(result, indent=1))

    lines = ["Same-seed parity with the local RDKit wheel (matched / compared):", "",
             "| Platform | bounds | ETKDG | MMFF energy | MMFF optimize |", "|---|---:|---:|---:|---:|"]
    for name, p in parity.items():
        lines.append(f"| {name} ({p['platform']}) | " + " | ".join(
            f"{p['lanes'][lane]['matched']} / {p['lanes'][lane]['compared']}" for lane in ("bounds",) + PARITY_LANES) + " |")
    lines += ["", "| Arm | " + " | ".join(f"seed {s} top-1/5/10" for s in seeds) + " | total top-1/5/10 |",
              "|---|" + "---:|" * (len(seeds) + 1)]
    for a in arms:
        cells = [f"{v['arms'][a]['top1']} / {v['arms'][a]['top5']} / {v['arms'][a]['top10']}" for v in seeds.values()]
        t = totals[a]
        lines.append(f"| `{a}` | " + " | ".join(cells) + f" | {t['top1']} / {t['top5']} / {t['top10']} |")
    lines += ["", "Scored in every arm: " + ", ".join(f"seed {s}: {v['common']}/{v['molecules']}" for s, v in seeds.items()),
              "", "Verdict: " + ", ".join(f"{k} = {'met' if v else 'NOT met'}" for k, v in verdict.items()),
              "", "Secondary (reported, not judged): " + ", ".join(f"{k} = {v}" for k, v in secondary.items())]
    Path(args.markdown).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
