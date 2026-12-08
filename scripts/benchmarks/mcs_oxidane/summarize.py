#!/usr/bin/env python3
"""Summarize per-pair medians only for completed, count-matched runs."""
import collections
import json
import statistics
import sys
from pathlib import Path

if len(sys.argv) != 2:
    raise SystemExit("usage: summarize.py RESULTS_DIR")
root = Path(sys.argv[1])
out = {}
for name in ("adjacent", "cross", "raw-adjacent"):
    rows = [json.loads(s) for s in (root / f"{name}.jsonl").read_text().splitlines()]
    query_file = root / f"{name}-query-check.jsonl"
    checks = ({(r["pair"], r["repeat"]): r for r in map(json.loads, query_file.read_text().splitlines())}
              if query_file.exists() else None)
    groups = collections.defaultdict(list)
    for row in rows:
        groups[row["pair"]].append(row)
    statuses = {arm: dict(collections.Counter(r.get(arm, {}).get("status", r.get("status", "missing")) for r in rows))
                for arm in ("chematic", "oxidane")}
    matched = {}
    for pair, runs in groups.items():
        if all("chematic" in r and "oxidane" in r and
               r["chematic"]["status"] == r["oxidane"]["status"] == "complete" and
               (r["chematic"]["atoms"], r["chematic"]["bonds"]) == (r["oxidane"]["atoms"], r["oxidane"]["bonds"]) and
               (checks is None or all(checks[(r["pair"], r["repeat"])][arm]["status"] == "valid"
                                      for arm in ("chematic", "oxidane")))
               for r in runs):
            matched[pair] = runs
    times = {arm: [statistics.median(r[arm]["ns"] for r in runs) for runs in matched.values()]
             for arm in ("chematic", "oxidane")}
    ratios = [o / c for c, o in zip(times["chematic"], times["oxidane"]) if c > 0]
    report = {"pairs": len(groups), "runs": len(rows), "statuses_by_run": statuses,
              "matched_pairs": len(matched), "query_checked": checks is not None,
              "excluded_pairs": sorted(set(groups) - set(matched)),
              "median_oxidane_over_chematic_time": statistics.median(ratios) if ratios else None,
              "oxidane_faster_pairs": sum(v < 1 for v in ratios),
              "median_pair_time_ns": {a: statistics.median(v) if v else None for a, v in times.items()},
              "worst_pair_median_ns": {a: max(v) if v else None for a, v in times.items()}}
    reference = root / f"{name}-rdkit.jsonl"
    if reference.exists():
        rdkit = {r["pair"]: r for r in map(json.loads, reference.read_text().splitlines())}
        report["rdkit_status_by_pair"] = dict(collections.Counter(r["status"] for r in rdkit.values()))
        report["matched_pairs_also_matching_rdkit"] = sum(
            rdkit[p]["status"] == "complete" and
            (rdkit[p]["atoms"], rdkit[p]["bonds"]) ==
            (runs[0]["chematic"]["atoms"], runs[0]["chematic"]["bonds"])
            for p, runs in matched.items())
    out[name] = report
print(json.dumps(out, indent=2, sort_keys=True))
