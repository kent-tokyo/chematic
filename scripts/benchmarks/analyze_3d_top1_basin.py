#!/usr/bin/env python3
"""Top-1/5/10 for first-conformer rules on bench_3d_top1_features_rdkit.py output.

``energy``: distance-dielectric energy order with 1.0 Å pruning (the
``dielectric="distance"`` compact ensemble). ``basin kT r``: the candidate with
the largest Σ exp(-(E_j - E_min)/kT) over candidates within r Å first, the
rest in energy order, same pruning (``first="basin"`` uses kT 1, r 1).

Usage: analyze_3d_top1_basin.py OUT.jsonl [...]
"""
import json
import sys

import numpy as np


def counts(path, rule, kt=1.0, radius=1.0):
    t = [0, 0, 0]
    for line in open(path):
        r = json.loads(line)
        e, rms, m = np.array(r["Ed"]), np.array(r["R"]), np.array(r["M"])
        order = list(np.argsort(e, kind="stable"))
        if rule == "basin":
            w = np.exp(-(e - e.min()) / kt)
            first = int(np.argmax(((m < radius) * w[None, :]).sum(1) - 1e-9 * e))
            order = [first] + [i for i in order if i != first]
        keep = []
        for i in order:
            if all(m[i][j] >= 1.0 for j in keep):
                keep.append(i)
            if len(keep) == 10:
                break
        for n, k in enumerate((1, 5, 10)):
            t[n] += int(rms[keep[:k]].min() <= 1.0)
    return t


if __name__ == "__main__":
    print("| set | rule | top-1 | top-5 | top-10 |\n|---|---|---:|---:|---:|")
    for path in sys.argv[1:]:
        for rule, kt, radius in (("energy", 1, 1), ("basin", 1.0, 1.0), ("basin", 2.0, 1.0), ("basin", 1.0, 0.75)):
            name = rule if rule == "energy" else f"basin kT {kt} r {radius}"
            print(f"| {path} | {name} | " + " | ".join(map(str, counts(path, rule, kt, radius))) + " |")
