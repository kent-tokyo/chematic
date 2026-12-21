#!/usr/bin/env python3
"""Compare native 3D MOL conversion probes in alternating process order."""
import argparse
import hashlib
import json
import platform
import re
import subprocess
from pathlib import Path


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corpus", type=Path)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=12)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("rounds must be positive")
    samples = []
    digest = None
    for iteration in range(args.rounds):
        probes = [("baseline", args.baseline), ("candidate", args.candidate)]
        if iteration % 2:
            probes.reverse()
        for name, executable in probes:
            result = subprocess.run(
                [str(executable.resolve()), str(args.corpus.resolve())],
                text=True, capture_output=True, check=True,
            )
            values = dict(re.findall(r"(count|median_ms|p95_ms|total_ms)=([0-9.]+)", result.stderr))
            if len(values) != 4:
                raise RuntimeError(f"unrecognized benchmark result: {result.stderr!r}")
            actual = hashlib.sha256(result.stdout.encode()).hexdigest()
            if digest is not None and actual != digest:
                raise RuntimeError(f"different conversion output in {name} round {iteration}")
            digest = actual
            samples.append({"build": name, "round": iteration,
                            **{key: float(value) for key, value in values.items()}})
    print(json.dumps({
        "corpus_sha256": sha256(args.corpus),
        "baseline_binary_sha256": sha256(args.baseline),
        "candidate_binary_sha256": sha256(args.candidate),
        "output_sha256": digest,
        "platform": platform.platform(),
        "python": platform.python_version(),
        "samples": samples,
    }, indent=2))


if __name__ == "__main__":
    main()
