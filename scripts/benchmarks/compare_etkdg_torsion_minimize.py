"""Compare saved torsion-only minimization runs from the wheel and source."""

import json
import math
import sys

with open(sys.argv[1]) as f:
    wheel = json.load(f)
with open(sys.argv[2]) as f:
    source = json.load(f)
if len(wheel) != len(source):
    raise ValueError("different row counts")
coordinate_differences = status_differences = 0
maximum_delta = 0.0
for w, s in zip(wheel, source, strict=True):
    if tuple(w[key] for key in ("index", "seed", "iterations")) != tuple(
        s[key] for key in ("index", "seed", "iterations")
    ):
        raise ValueError("different cases or order")
    if len(w["coords"]) != len(s["coords"]):
        raise ValueError("different coordinate counts")
    if not all(math.isfinite(v) for v in w["coords"] + s["coords"]):
        raise ValueError("nonfinite coordinate")
    delta = max(abs(a - b) for a, b in zip(w["coords"], s["coords"], strict=True))
    maximum_delta = max(maximum_delta, delta)
    coordinate_differences += delta != 0.0
    status_differences += w["status"] != s["status"]
print(
    f"rows={len(wheel)} coordinate_differences={coordinate_differences} "
    f"max_delta={maximum_delta} status_differences={status_differences}"
)
