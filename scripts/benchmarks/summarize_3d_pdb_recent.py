#!/usr/bin/env python3
"""Summarize bench_3d_pdb_recent.py shard outputs into JSON and Markdown."""
import argparse
import json
import statistics
from pathlib import Path


def pct(values, q):
    values = sorted(values)
    if not values:
        return None
    return values[min(len(values) - 1, int(q * (len(values) - 1) + 0.5))]


def best(row, arm, key, k=None):
    vals = row["arms"][arm].get(key) or []
    vals = vals[:k] if k else vals
    return min(vals) if vals else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--json", required=True)
    ap.add_argument("--markdown", required=True)
    args = ap.parse_args()
    rows, confs = [], None
    for path in args.inputs:
        data = json.loads(Path(path).read_text())
        confs = data["confs"]
        rows += data["rows"]
    rows.sort(key=lambda r: r["name"])
    arms = [a for a in ("rdkit-v3", "rdkit-v4", "chematic", "chematic-v4")
            if any(r["arms"].get(a, {}).get("outcome") not in (None, "unsupported") for r in rows)]
    common = [r for r in rows if all(r["arms"][a].get("outcome") == "ok" for a in arms)]
    out = {"molecules": len(rows), "common": len(common), "confs": confs, "arms": {}}
    ks = [k for k in (1, 5, 10) if k < confs] + [confs]
    for arm in arms:
        s = {"outcomes": {}}
        for r in rows:
            o = r["arms"][arm].get("outcome")
            s["outcomes"][o] = s["outcomes"].get(o, 0) + 1
        s["short_ensembles"] = sum(1 for r in rows if r["arms"][arm].get("outcome") == "ok"
                                   and r["arms"][arm]["n"] < confs)
        for stage in ("rms_embedded", "rms_optimized"):
            for k in ks:
                vals = [best(r, arm, stage, k) for r in common]
                s[f"{stage}_best{k}"] = {
                    "median": statistics.median(vals), "p90": pct(vals, 0.9),
                    "le_0.5": sum(v <= 0.5 for v in vals), "le_1.0": sum(v <= 1.0 for v in vals),
                    "le_1.5": sum(v <= 1.5 for v in vals), "le_2.0": sum(v <= 2.0 for v in vals)}
        vals = [r["arms"][arm]["rms_lowest_energy"] for r in common]
        s["rms_lowest_energy"] = {"median": statistics.median(vals),
                                  "le_1.0": sum(v <= 1.0 for v in vals), "le_2.0": sum(v <= 2.0 for v in vals)}
        s["kept_0.5_median"] = statistics.median(r["arms"][arm]["kept_0.5"] for r in common)
        s["converged_fraction"] = (sum(r["arms"][arm]["converged"] for r in common)
                                   / max(1, sum(r["arms"][arm]["n"] for r in common)))
        for t in ("embed_s", "opt_s"):
            vals = [r["arms"][arm][t] for r in common]
            s[t] = {"median": statistics.median(vals), "p90": pct(vals, 0.9), "total": sum(vals)}
        out["arms"][arm] = s
    pairs = {}
    for a in arms:
        for b in arms:
            if a < b:
                da = [best(r, a, "rms_optimized") - best(r, b, "rms_optimized") for r in common]
                pairs[f"{a} vs {b}"] = {"a_better_0.1": sum(d < -0.1 for d in da),
                                        "b_better_0.1": sum(d > 0.1 for d in da),
                                        "identical_0.01": sum(abs(d) <= 0.01 for d in da)}
    out["paired_best_optimized"] = pairs
    Path(args.json).write_text(json.dumps(out, indent=1))

    lines = [f"Molecules: {len(rows)}; scored in every arm: {len(common)}; {confs} conformers per arm.", "",
             "| | " + " | ".join(arms) + " |", "|---|" + "---:|" * len(arms)]

    def line(label, fn):
        lines.append(f"| {label} | " + " | ".join(fn(out["arms"][a]) for a in arms) + " |")

    line("Outcomes", lambda s: ", ".join(f"{k} {v}" for k, v in sorted(s["outcomes"].items())))
    line("Short ensembles", lambda s: str(s["short_ensembles"]))
    for stage, label in (("rms_embedded", "embedded"), ("rms_optimized", "MMFF")):
        for k in ks:
            line(f"Best of {k} ({label}): median Å / ≤1 Å / ≤2 Å",
                 lambda s, k=k, st=stage: "{:.2f} / {} / {}".format(
                     s[f"{st}_best{k}"]["median"], s[f"{st}_best{k}"]["le_1.0"], s[f"{st}_best{k}"]["le_2.0"]))
    line("Lowest-energy conformer: median Å / ≤1 Å", lambda s: "{:.2f} / {}".format(
        s["rms_lowest_energy"]["median"], s["rms_lowest_energy"]["le_1.0"]))
    line("Conformers kept at 0.5 Å (median)", lambda s: f"{s['kept_0.5_median']}")
    line("MMFF converged", lambda s: f"{100 * s['converged_fraction']:.1f}%")
    line("Embed s/molecule median (p90)", lambda s: "{:.3f} ({:.3f})".format(s["embed_s"]["median"], s["embed_s"]["p90"]))
    line("MMFF s/molecule median (p90)", lambda s: "{:.3f} ({:.3f})".format(s["opt_s"]["median"], s["opt_s"]["p90"]))
    lines += ["", "Paired best-of-all MMFF RMSD (difference > 0.1 Å):", ""]
    for key, v in pairs.items():
        lines.append(f"- {key}: first better {v['a_better_0.1']}, second better {v['b_better_0.1']}, "
                     f"within 0.01 Å {v['identical_0.01']}")
    Path(args.markdown).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
