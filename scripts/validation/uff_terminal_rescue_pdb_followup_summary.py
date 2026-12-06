#!/usr/bin/env python3
"""Summarize follow-up rows and verify the uncompressed parent digest."""
import collections
import gzip
import hashlib
import json
import sys
from pathlib import Path

def read(path):
    path = Path(path)
    return gzip.open(path, "rb").read() if path.suffix == ".gz" else path.read_bytes()

source = read(sys.argv[1])
follow = [json.loads(line) for line in read(sys.argv[2]).splitlines()]
meta, rows = follow[0], follow[1:]
assert meta["source_sha256"] == hashlib.sha256(source).hexdigest()
original = [json.loads(line) for line in source.splitlines()][1:]
selected = [r["index"] for r in original if r["outcome"] == "returned" and not r["report"]["passes_screen"]]
assert len(rows) == meta["input_count"] and [r["source_index"] for r in rows] == selected
counts = collections.Counter(r["outcome"] for r in rows)
for r in rows:
    if r["outcome"] == "returned":
        report = r["report"]
        counts["passes_screen"] += report["passes_screen"]
        counts["rescued"] += report["rescued"]
        counts["attempted_retry"] += report["attempts"] > 0
        if not report["passes_screen"]:
            if report["baseline"]["status"] != 0:
                counts["failed_baseline_nonzero_status"] += 1
            elif report["baseline"]["max_abs_gradient"] > 0.01:
                counts["failed_baseline_large_gradient"] += 1
            else:
                counts["failed_geometry_or_stereo_screen"] += 1
print(json.dumps({"input": len(rows), "counts": dict(sorted(counts.items()))}, indent=2))
