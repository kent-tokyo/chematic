#!/usr/bin/env python3
"""Time a deliberately nonchemical dense CTAB under a per-process deadline."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time


def dense_block():
    """A nine-carbon complete graph attached to a wedged three-bond phosphorus."""
    n = 9
    points = [(0., 0.), (1., 0.), (-.5, 1.), (-.5, -1.)]
    points += [(2. + i, 2. + i % 2) for i in range(n - 3)]
    bonds = [(1, 2, 1), (1, 3, 0), (1, 4, 0)]
    bonds += [(i + 2, j + 2, 0) for i in range(n) for j in range(i + 1, n)]
    rows = ["dense test", "  generated       2D", "",
            f"{len(points):3}{len(bonds):3}  0  0  0  0  0  0  0  0999 V2000"]
    rows += [f"{x:10.4f}{y:10.4f}{0.:10.4f} {'P' if i == 0 else 'C':<3} 0  0  0  0  0  0  0  0  0  0  0  0"
             for i, (x, y) in enumerate(points)]
    rows += [f"{a:3}{b:3}{1:3}{stereo:3}  0  0  0" for a, b, stereo in bonds]
    return "\n".join([*rows, "M  END", ""])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-pythonpath", required=True)
    parser.add_argument("--candidate-pythonpath", required=True)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=5.0)
    args = parser.parse_args()
    if not 1 <= args.rounds <= 20 or not 0 < args.timeout <= 30:
        parser.error("rounds must be 1–20 and timeout must be greater than 0 and at most 30 seconds")
    block = dense_block()
    samples = []
    code = 'import chematic,sys; print(chematic.convert_format(sys.stdin.read(), "mol", "smiles"))'
    for number in range(args.rounds):
        builds = [("baseline", args.baseline_pythonpath), ("candidate", args.candidate_pythonpath)]
        if number % 2:
            builds.reverse()
        for name, path in builds:
            start = time.perf_counter()
            try:
                run = subprocess.run([sys.executable, "-c", code], input=block, text=True,
                                     capture_output=True, timeout=args.timeout,
                                     env={**os.environ, "PYTHONPATH": path})
                elapsed = time.perf_counter() - start
                samples.append({"build": name, "round": number, "status": "ok" if run.returncode == 0 else "failed",
                                "elapsed_seconds": elapsed,
                                "output_sha256": hashlib.sha256(run.stdout.encode()).hexdigest(),
                                "error": run.stderr[-200:]})
            except subprocess.TimeoutExpired:
                samples.append({"build": name, "round": number, "status": "timeout"})
    print(json.dumps({"input_sha256": hashlib.sha256(block.encode()).hexdigest(),
                      "timeout_seconds": args.timeout, "samples": samples}, indent=2))


if __name__ == "__main__":
    main()
