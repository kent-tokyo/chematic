"""Compare per-term inversion energy and gradient on identical coordinates."""
import json
import sys

with open(sys.argv[1]) as stream:
    wheel = json.load(stream)
for filename in sys.argv[2:]:
    with open(filename) as stream:
        source = json.load(stream)
    if len(wheel) != len(source):
        raise ValueError("different numbers of terms")
    pairs = list(zip(wheel, source, strict=True))
    if any(len(a["gradient"]) != len(b["gradient"]) for a, b in pairs):
        raise ValueError("different gradient sizes")
    print(filename, "terms", len(pairs),
          "exact energy", sum(a["energy"] == b["energy"] for a, b in pairs),
          "exact gradient", sum(a["gradient"] == b["gradient"] for a, b in pairs),
          "max energy delta", max(abs(a["energy"] - b["energy"]) for a, b in pairs),
          "max gradient component delta", max(abs(x - y) for a, b in pairs
                                                for x, y in zip(a["gradient"], b["gradient"], strict=True)))
