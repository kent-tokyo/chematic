#!/usr/bin/env python3
"""Grade 2D MOL-to-CDXML on a range of pinned CIPVS source records.

The input range is one-based and inclusive. Excluded truth and unsupported
input cases are reported explicitly, not counted as successes or failures.
"""
import argparse
import json

import adapters
import runner
from referee import cipvs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", help="directory containing the three pinned suite files")
    parser.add_argument("--start", type=int, default=220)
    parser.add_argument("--end", type=int, default=254)
    args = parser.parse_args()
    if args.start < 1 or args.end < args.start:
        parser.error("invalid source range")
    adapter = adapters.ChematicAdapter()
    for index in range(args.start - 1, args.end):
        name, truth, info = cipvs.load_case(args.suite, index)
        if truth is None:
            for order in ("orig", "perm"):
                print(json.dumps({"id": name, "order": order, "outcome": "excluded_truth", "reason": info["excluded"]}), flush=True)
            continue
        inputs, _notes = runner.make_inputs(name, truth, truth.coords)
        for order, variants in inputs.items():
            result = runner.grade_path(adapter, truth, variants, "mol", "cdxml")
            print(json.dumps({"id": name, "order": order, **result}), flush=True)


if __name__ == "__main__":
    main()
