"""Compare three isolated force-field runs on the same coordinates."""

import json
import math
import sys
from pathlib import Path

wheel, baseline, fused = (json.loads(Path(p).read_text()) for p in sys.argv[1:4])
if not len(wheel) == len(baseline) == len(fused):
    raise ValueError("different record counts")
rows = []
for w, b, f in zip(wheel, baseline, fused, strict=True):
    if (
        not (w["index"], w["iterations"])
        == (b["index"], b["iterations"])
        == (f["index"], f["iterations"])
    ):
        raise ValueError("different cases")
    if not len(w["coords"]) == len(b["coords"]) == len(f["coords"]):
        raise ValueError("different dimensions")
    if not all(math.isfinite(v) for row in (w, b, f) for v in row["coords"]):
        raise ValueError("nonfinite coordinate")
    rows.append(
        {
            "index": w["index"],
            "iterations": w["iterations"],
            "wheel_status": w["status"],
            "baseline_status": b["status"],
            "fused_status": f["status"],
            "baseline_max_delta": max(
                abs(x - y) for x, y in zip(w["coords"], b["coords"], strict=True)
            ),
            "fused_max_delta": max(
                abs(x - y) for x, y in zip(w["coords"], f["coords"], strict=True)
            ),
        }
    )
Path(sys.argv[4]).write_text(json.dumps(rows, indent=1, allow_nan=False) + "\n")
for iteration in sorted(set(row["iterations"] for row in rows)):
    subset = [row for row in rows if row["iterations"] == iteration]
    print(
        iteration,
        "rows",
        len(subset),
        "exact baseline",
        sum(r["baseline_max_delta"] == 0 for r in subset),
        "exact fused",
        sum(r["fused_max_delta"] == 0 for r in subset),
        "status mismatches",
        sum(
            r["wheel_status"] != r["baseline_status"]
            or r["wheel_status"] != r["fused_status"]
            for r in subset
        ),
    )
