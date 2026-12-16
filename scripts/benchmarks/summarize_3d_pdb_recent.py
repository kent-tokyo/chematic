#!/usr/bin/env python3
"""Summarize bench_3d_pdb_recent.py shard outputs into JSON and Markdown."""
import argparse
import json
import statistics
from pathlib import Path

if __package__:
    from .path_utilities import paths_alias
else:
    from path_utilities import paths_alias


def pct(values, q):
    values = sorted(values)
    if not values:
        return None
    return values[min(len(values) - 1, int(q * (len(values) - 1) + 0.5))]


def best(row, arm, key, k=None):
    vals = row["arms"][arm].get(key) or []
    vals = vals[:k] if k else vals
    return min(vals) if vals else None


def load_shard(path):
    def reject_constant(value):
        raise ValueError(f'non-finite JSON value: {value}')

    data = json.loads(Path(path).read_text(), parse_constant=reject_constant)
    if not isinstance(data, dict) or type(data.get('confs')) is not int or data['confs'] <= 0:
        raise ValueError(f'invalid conformer count in {path}')
    if type(data.get('seed')) is not int:
        raise ValueError(f'invalid random seed in {path}')
    if not isinstance(data.get('rows'), list):
        raise ValueError(f'invalid row list in {path}')
    for row in data['rows']:
        if not isinstance(row, dict) or not isinstance(row.get('name'), str) or not row['name']:
            raise ValueError(f'invalid molecule identity in {path}')
        if not isinstance(row.get('arms'), dict) or not row['arms']:
            raise ValueError(f'missing benchmark arms in {path}')
        for arm, result in row['arms'].items():
            if not isinstance(arm, str) or not arm or not isinstance(result, dict) or not isinstance(result.get('outcome'), str) or not result['outcome']:
                raise ValueError(f'invalid benchmark outcome in {path}')
    return data


def selection_orders(a):
    """Conformer orders from the arm's own MMFF energies and RMS matrix only.

    ``seed``: as generated. ``energy``: by MMFF energy. ``eprune0.5``/``eprune1.0``:
    energy order, greedily skipping conformers within the threshold (aligned
    heavy-atom RMS, fixed atom order) of one already kept; skipped ones follow.
    Thresholds were chosen on the RDKit cdk2/bzr development set before this
    set was scored.
    """
    n, energy, mat = len(a["rms_optimized"]), a["energy"], a["rms_matrix"]

    def rms(i, j):
        return 0.0 if i == j else mat[max(i, j)][min(i, j)]

    by_energy = sorted(range(n), key=lambda i: float("inf") if energy[i] is None else energy[i])
    out = {"seed": list(range(n)), "energy": by_energy}
    for t in (0.5, 1.0):
        kept = []
        for i in by_energy:
            if all(rms(i, k) >= t for k in kept):
                kept.append(i)
        out[f"eprune{t}"] = kept + [i for i in by_energy if i not in kept]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--json", required=True)
    ap.add_argument("--markdown", required=True)
    args = ap.parse_args()
    if any(paths_alias(path, other) for i, path in enumerate(args.inputs) for other in args.inputs[i + 1:]):
        ap.error('input shards must be distinct files')
    if paths_alias(args.json, args.markdown) or any(
        paths_alias(output, input_path)
        for output in (args.json, args.markdown) for input_path in args.inputs
    ):
        ap.error('summary outputs must be distinct from one another and all input shards')
    rows, confs, seed = [], None, None
    for path in args.inputs:
        try:
            data = load_shard(path)
        except (OSError, ValueError) as error:
            ap.error(str(error))
        if confs is not None and (data["confs"] != confs or data["seed"] != seed):
            ap.error("all shards must use the same candidate count and seed")
        confs = data["confs"]
        seed = data["seed"]
        rows += data["rows"]
    rows.sort(key=lambda r: r["name"])
    if rows and any(set(r['arms']) != set(rows[0]['arms']) for r in rows):
        ap.error('benchmark arms differ between molecule rows')
    names = sorted({a for r in rows for a in r["arms"]}, key=lambda a: (not a.startswith("rdkit"), a))
    arms = [a for a in names
            if any(r["arms"].get(a, {}).get("outcome") is not None for r in rows)]
    common = [r for r in rows if arms and all(r["arms"][a].get("outcome") == "ok" for a in arms)]
    out = {"molecules": len(rows), "common": len(common), "confs": confs, "seed": seed, "arms": {}}
    if not common:
        lines = [f"Molecules: {len(rows)}; scored in every arm: 0; {confs} conformers per arm.",
                 "", "No common successful molecules; recovery and timing are unavailable."]
        for arm in arms:
            outcomes = {}
            for row in rows:
                value = row["arms"][arm].get("outcome")
                outcomes[value] = outcomes.get(value, 0) + 1
            out["arms"][arm] = {"outcomes": outcomes}
            lines.append(f"- {arm}: " + ", ".join(f"{key} {value}" for key, value in sorted(outcomes.items())))
        Path(args.json).write_text(json.dumps(out, indent=1))
        Path(args.markdown).write_text("\n".join(lines) + "\n")
        print("\n".join(lines))
        return
    ks = [k for k in (1, 5, 10) if k < confs] + [confs]
    for arm in arms:
        s = {"outcomes": {}}
        for r in rows:
            o = r["arms"][arm].get("outcome")
            s["outcomes"][o] = s["outcomes"].get(o, 0) + 1
        expected = 10 if arm.endswith("10") else confs
        s["short_ensembles"] = sum(1 for r in rows if r["arms"][arm].get("outcome") == "ok"
                                   and r["arms"][arm]["n"] < expected)
        for stage in ("rms_embedded", "rms_optimized"):
            for k in ks:
                vals = [best(r, arm, stage, k) for r in common]
                if any(v is None for v in vals):
                    s[f"{stage}_best{k}"] = None
                    continue
                s[f"{stage}_best{k}"] = {
                    "median": statistics.median(vals), "p90": pct(vals, 0.9),
                    "le_0.5": sum(v <= 0.5 for v in vals), "le_1.0": sum(v <= 1.0 for v in vals),
                    "le_1.5": sum(v <= 1.5 for v in vals), "le_2.0": sum(v <= 2.0 for v in vals)}
        vals = [r["arms"][arm]["rms_lowest_energy"] for r in common]
        s["rms_lowest_energy"] = {"median": statistics.median(vals),
                                  "le_1.0": sum(v <= 1.0 for v in vals), "le_2.0": sum(v <= 2.0 for v in vals)}
        sel = {}
        for r in common:
            a = r["arms"][arm]
            for name, order in selection_orders(a).items():
                for k in (1, 3, 5, 10):
                    sel.setdefault(name, {}).setdefault(k, []).append(
                        min(a["rms_optimized"][i] for i in order[:k]))
        s["selection"] = {name: {str(k): {"median": statistics.median(v), "le_1.0": sum(x <= 1.0 for x in v),
                                          "le_1.5": sum(x <= 1.5 for x in v)}
                                 for k, v in ks_.items()} for name, ks_ in sel.items()}
        s["kept_0.5_median"] = statistics.median(r["arms"][arm]["kept_0.5"] for r in common)
        s["converged_fraction"] = (sum(r["arms"][arm]["converged"] for r in common)
                                   / max(1, sum(r["arms"][arm]["n"] for r in common)))
        for t in ("embed_s", "opt_s"):
            vals = [r["arms"][arm][t] for r in common]
            s[t] = {"median": statistics.median(vals), "p90": pct(vals, 0.9), "p95": pct(vals, 0.95), "total": sum(vals)}
        totals = [r["arms"][arm]["embed_s"] + r["arms"][arm]["opt_s"] for r in common]
        s["total_s"] = {"median": statistics.median(totals), "p95": pct(totals, 0.95)}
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
    for stage, label in (("rms_embedded", "embedded"), ("rms_optimized", "optimized")):
        for k in ks:
            line(f"Best of {k} ({label}): median Å / ≤1 Å / ≤2 Å",
                 lambda s, k=k, st=stage: "not available" if s[f"{st}_best{k}"] is None else "{:.2f} / {} / {}".format(
                     s[f"{st}_best{k}"]["median"], s[f"{st}_best{k}"]["le_1.0"], s[f"{st}_best{k}"]["le_2.0"]))
    line("Lowest-energy conformer: median Å / ≤1 Å", lambda s: "{:.2f} / {}".format(
        s["rms_lowest_energy"]["median"], s["rms_lowest_energy"]["le_1.0"]))
    line("Conformers kept at 0.5 Å (median)", lambda s: f"{s['kept_0.5_median']}")
    line("Returned conformers with status 0", lambda s: f"{100 * s['converged_fraction']:.1f}%")
    line("Embed s/molecule median (p90)", lambda s: "{:.3f} ({:.3f})".format(s["embed_s"]["median"], s["embed_s"]["p90"]))
    line("Optimization s/molecule median (p90)", lambda s: "{:.3f} ({:.3f})".format(s["opt_s"]["median"], s["opt_s"]["p90"]))
    lines += ["", "First k optimized conformers by order (median best RMSD Å / ≤1 Å count):", "",
              "| arm | order | k=1 | k=3 | k=5 | k=10 |", "|---|---|---:|---:|---:|---:|"]
    for a in arms:
        for name, v in out["arms"][a]["selection"].items():
            lines.append(f"| {a} | {name} | " + " | ".join(
                "{:.2f} / {}".format(v[k]["median"], v[k]["le_1.0"]) for k in ("1", "3", "5", "10")) + " |")
    lines += ["", "Paired best-of-all optimized RMSD (difference > 0.1 Å):", ""]
    for key, v in pairs.items():
        lines.append(f"- {key}: first better {v['a_better_0.1']}, second better {v['b_better_0.1']}, "
                     f"within 0.01 Å {v['identical_0.01']}")
    Path(args.markdown).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
