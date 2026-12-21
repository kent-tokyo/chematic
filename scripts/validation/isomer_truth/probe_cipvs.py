#!/usr/bin/env python3
"""Reproduce selected CIP Validation Suite conversion outcomes as JSONL.

The input directory must contain the three files pinned by referee.cipvs.
Uses the installed chematic module and the same inputs and referee as the
full truth run; each row identifies its molecule, atom order and path.
"""
from __future__ import annotations

import argparse
import json

import adapters
import runner
from referee import cipvs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", help="directory containing the pinned suite files")
    parser.add_argument("--ids", nargs="+", default=[
        "VS191", "VS229", "VS245", "VS249", "VS254", "VS272", "VS293",
    ])
    parser.add_argument("--all-paths", action="store_true",
                        help="grade all 12 reference conversion paths, not only the two default paths")
    args = parser.parse_args()
    wanted = set(args.ids)
    found = set()
    adapter = adapters.ChematicAdapter()
    for name, truth, info in cipvs.load(args.suite):
        if name not in wanted:
            continue
        found.add(name)
        if truth is None:
            print(json.dumps({"id": name, "outcome": "excluded", "reason": info["excluded"]}), flush=True)
            if found == wanted:
                break
            continue
        inputs, notes = runner.make_inputs(name, truth, truth.coords)
        for order, variants in inputs.items():
            paths = runner.PATHS if args.all_paths else (("mol3d", "smi"), ("mol", "cdxml"))
            for src, dst in paths:
                result = runner.grade_path(adapter, truth, variants, src, dst)
                print(json.dumps({"id": name, "order": order, "path": f"{src}->{dst}",
                                  "version": adapter.version, "notes": notes, **result}), flush=True)
        if found == wanted:
            break
    if missing := wanted - found:
        parser.error("IDs not found in suite: " + ", ".join(sorted(missing)))


if __name__ == "__main__":
    main()
