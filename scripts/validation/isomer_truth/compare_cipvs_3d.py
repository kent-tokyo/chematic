#!/usr/bin/env python3
"""Compare two JSONL outputs from sample_cipvs_3d.py by molecule and order."""
import argparse
import collections
import json


def read(path):
    rows = {}
    with open(path, encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            row = json.loads(line)
            key = (row["id"], row["order"])
            if key in rows or row["path"] != "mol3d->smi":
                raise ValueError(f"{path}:{number}: duplicate key or unexpected path")
            rows[key] = row
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline")
    parser.add_argument("candidate")
    args = parser.parse_args()
    baseline, candidate = read(args.baseline), read(args.candidate)
    if not baseline or baseline.keys() != candidate.keys():
        parser.error("inputs must have the same nonempty set of molecule/order keys")
    unavailable = {"timeout", "worker_error", "excluded_input", "excluded"}
    compared = [key for key in baseline if baseline[key]["outcome"] not in unavailable
                and candidate[key]["outcome"] not in unavailable]
    transitions = collections.Counter((baseline[key]["outcome"], candidate[key]["outcome"]) for key in compared)
    result = {
        "count": len(baseline),
        "compared": len(compared),
        "incomparable": len(baseline) - len(compared),
        "baseline_outcomes": dict(collections.Counter(row["outcome"] for row in baseline.values())),
        "candidate_outcomes": dict(collections.Counter(row["outcome"] for row in candidate.values())),
        "transitions": {f"{a} -> {b}": n for (a, b), n in sorted(transitions.items())},
        "changes": [{"id": key[0], "order": key[1], "baseline": baseline[key]["outcome"], "candidate": candidate[key]["outcome"]} for key in sorted(compared) if baseline[key]["outcome"] != candidate[key]["outcome"]],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
