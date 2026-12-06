#!/usr/bin/env python3
"""Summarize a complete uff_terminal_rescue_pdb_probe JSONL (or JSONL.gz)."""
import collections
import gzip
import json
import sys
from pathlib import Path

path = Path(sys.argv[1])
opener = gzip.open if path.suffix == ".gz" else open
with opener(path, "rt") as stream:
    records = [json.loads(line) for line in stream]
metadata, rows = records[0], records[1:]
assert metadata["record"] == "metadata"
assert len(rows) == metadata["input_count"]
assert [r["index"] for r in rows] == list(range(len(rows)))
counts = collections.Counter()
errors = collections.Counter()
for row in rows:
    outcome = row["outcome"]
    counts[outcome] += 1
    if outcome == "exception":
        errors[f'{row["error_type"]}: {row["error"]}'] += 1
    if outcome != "returned":
        continue
    report = row["report"]
    counts["rescued"] += report["rescued"]
    counts["passes_screen"] += report["passes_screen"]
    counts["attempted_retry"] += report["attempts"] > 0
    base = report["baseline"]
    if not report["passes_screen"]:
        if base["status"] != 0:
            counts["failed_baseline_nonzero_status"] += 1
        elif base["max_abs_gradient"] > metadata["parameters"]["gradient_tolerance"]:
            counts["failed_baseline_large_gradient"] += 1
        else:
            counts["failed_geometry_or_stereo_screen"] += 1
print(json.dumps({"input": len(rows), "counts": dict(sorted(counts.items())),
                  "errors": dict(sorted(errors.items()))}, indent=2))
