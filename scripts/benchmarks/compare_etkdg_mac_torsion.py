"""Count exact matches for the pinned macOS wheel and source diagnostic."""
import json
import sys

with open(sys.argv[1]) as stream:
    wheel = json.load(stream)["cases"]
for filename in sys.argv[2:]:
    with open(filename) as stream:
        source = json.load(stream)
    if len(wheel) != len(source):
        raise ValueError("different case counts")
    aggregates, terms = [], []
    for a, b in zip(wheel, source, strict=True):
        if (a["index"], a["seed"]) != (b["index"], b["seed"]):
            raise ValueError("different cases or order")
        if len(a["per_term"]) != len(b["per_term"]):
            raise ValueError("different term counts")
        aggregates.append((a, b["aggregate"]))
        terms.extend(zip(a["per_term"], b["per_term"], strict=True))
    print(filename)
    for label, pairs in (("aggregate", aggregates), ("term", terms)):
        print(label, len(pairs), "energy exact", sum(a["energy"] == b["energy"] for a, b in pairs),
              "gradient exact", sum(a["gradient"] == b["gradient"] for a, b in pairs))
