#!/usr/bin/env python3
"""Merge pubchem_prefix_rdkit_rescan.py shard outputs and compare to a baseline.

The baseline is the exclusion list of the 2026-12-08 ten-million selection
(``benchmarks/2026-12-08-pubchem-hetero-aromaticity/baseline-exclusions.jsonl``):
215 RDKit errors, 604 ``atom_count`` differences and 130 Morgan differences
against chematic 1.3.1. Reports every remaining mismatch and whether it was
already known.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys

MISMATCH = ("chematic_error", "rdkit_num_atoms_mismatch", "fingerprint_mismatch")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("shards", nargs="+")
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--markdown", required=True)
    args = ap.parse_args()

    shards = sorted((json.load(open(p)) for p in args.shards), key=lambda s: s["start"])
    for prev, nxt in zip(shards, shards[1:]):
        if prev["end"] != nxt["start"]:
            raise SystemExit(f"shard gap/overlap at {prev['end']} / {nxt['start']}")
    counts: collections.Counter[str] = collections.Counter()
    rows = []
    for s in shards:
        counts.update(s["counts"])
        rows.extend(s["rows"])
    # Keyed by CID: PubChem rewrites the bulk file, so row positions of a
    # later download can shift against the recorded prefix.
    baseline = {}
    for line in open(args.baseline):
        r = json.loads(line)
        baseline[r["cid"]] = r["reason"]
    baseline_counts = collections.Counter(baseline.values())

    by_cid = {r["cid"]: r for r in rows}
    transitions: collections.Counter[str] = collections.Counter()
    for cid, old in baseline.items():
        now = by_cid.get(cid, {}).get("reason", "ok")
        transitions[f"{old} -> {now}"] += 1
    mismatches = [r for r in rows if r["reason"] in MISMATCH]
    new = [r for r in mismatches if r["cid"] not in baseline]

    summary = {
        "rows_seen": sum(s["rows_seen"] for s in shards),
        "range": [shards[0]["start"], shards[-1]["end"]],
        "rdkit_version": shards[0]["rdkit_version"],
        "chematic_version": shards[0]["chematic_version"],
        "counts": dict(counts),
        "baseline_counts": dict(baseline_counts),
        "baseline_transitions": dict(sorted(transitions.items())),
        "mismatches": mismatches,
        "new_mismatches": len(new),
        "explicit_h_model_rows": counts.get("explicit_h_model", 0),
    }
    json.dump(summary, open(args.output, "w"), indent=1)

    out = ["## PubChem prefix rescan: chematic vs RDKit", ""]
    out.append(f"Rows {summary['range'][0]:,}..{summary['range'][1]:,} "
               f"({summary['rows_seen']:,} seen); RDKit {summary['rdkit_version']}, "
               f"chematic {summary['chematic_version']}.")
    out += ["", "| Category | Count |", "|---|---:|"]
    for k in ("ok", "explicit_h_model", "rdkit_error", *MISMATCH):
        out.append(f"| {k} | {counts.get(k, 0):,} |")
    out += ["", "| Baseline (1.3.1) -> now | Rows |", "|---|---:|"]
    for k, v in summary["baseline_transitions"].items():
        out.append(f"| {k} | {v} |")
    out += ["", f"Mismatches: {len(mismatches)} (new vs baseline: {len(new)})", ""]
    for r in mismatches[:200]:
        detail = f" ({r.get('error_type', '')}: {r['error']})" if "error" in r else ""
        out.append(f"- {r['reason']} CID {r['cid']}{detail}: `{r['smiles']}`")
    open(args.markdown, "w").write("\n".join(out) + "\n")
    print("\n".join(out[:40]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
