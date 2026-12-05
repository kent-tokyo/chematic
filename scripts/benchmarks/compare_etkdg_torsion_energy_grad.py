"""Compare the pinned RDKit wheel probe with the source-level Rust probe."""

import json
import sys

with open(sys.argv[1]) as f:
    wheel = json.load(f)["cases"]
with open(sys.argv[2]) as f:
    source = json.load(f)
if len(wheel) != len(source):
    raise ValueError("different case counts")
max_energy = max_gradient = 0.0
term_count = 0
for a, b in zip(wheel, source, strict=True):
    if (a["index"], a["seed"]) != (b["index"], b["seed"]):
        raise ValueError("different cases or order")
    if len(a["per_term"]) != len(b["per_term"]):
        raise ValueError("different term counts")
    term_count += len(a["per_term"])
    for x, y in [(a, b["aggregate"]), *zip(a["per_term"], b["per_term"], strict=True)]:
        max_energy = max(max_energy, abs(x["energy"] - y["energy"]))
        if len(x["gradient"]) != len(y["gradient"]):
            raise ValueError("different gradient lengths")
        max_gradient = max(
            max_gradient,
            *(abs(u - v) for u, v in zip(x["gradient"], y["gradient"], strict=True)),
        )
print(
    f"cases={len(wheel)} terms={term_count} max_energy_delta={max_energy} max_gradient_delta={max_gradient}"
)
