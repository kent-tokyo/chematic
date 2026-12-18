#!/usr/bin/env python3
"""Grade pinned CIPVS 3D inputs in isolated processes with per-case limits.

Timeouts and worker errors are reported explicitly and never counted as
chemical mismatches or successful evaluations. Run separately for each
installed chematic build; compare only cases completed in both runs.
"""
import argparse
import json
import math
import subprocess
import sys

import adapters
import runner
from referee import cipvs


def worker(suite, index):
    name, truth, info = cipvs.load_case(suite, index)
    if truth is None:
        return [{"id": name, "order": order, "path": "mol3d->smi", "outcome": "excluded_input", "reason": info["excluded"]} for order in ("orig", "perm")]
    inputs, _notes = runner.make_inputs(name, truth, truth.coords)
    return [{"id": name, "order": order, "path": "mol3d->smi", **runner.grade_path(adapters.ChematicAdapter(), truth, variants, "mol3d", "smi")} for order, variants in inputs.items()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite")
    parser.add_argument("--start", type=int, default=0, help="zero-based source record")
    parser.add_argument("--end", type=int, help="exclusive source record")
    parser.add_argument("--timeout", type=float, default=5.0, help="seconds per source record")
    parser.add_argument("--worker", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker is not None:
        print(json.dumps(worker(args.suite, args.worker)))
        return
    records = cipvs._records(args.suite)
    end = len(records) if args.end is None else args.end
    if not math.isfinite(args.timeout) or args.timeout <= 0 or not (0 <= args.start < end <= len(records)):
        parser.error("invalid source range or timeout")
    for index in range(args.start, end):
        name = records[index][0][1]
        command = [sys.executable, __file__, args.suite, "--worker", str(index)]
        try:
            result = subprocess.run(command, capture_output=True, text=True, timeout=args.timeout, check=False)
            if result.returncode:
                raise RuntimeError(f"worker exit {result.returncode}: {result.stderr[-300:]}")
            rows = json.loads(result.stdout)
            if {r["order"] for r in rows} != {"orig", "perm"} or any(r["id"] != name for r in rows):
                raise RuntimeError("worker returned unexpected records")
        except subprocess.TimeoutExpired:
            rows = [{"id": name, "order": order, "path": "mol3d->smi", "outcome": "timeout"} for order in ("orig", "perm")]
        except (ValueError, KeyError, TypeError, RuntimeError) as exc:
            rows = [{"id": name, "order": order, "path": "mol3d->smi", "outcome": "worker_error", "reason": str(exc)} for order in ("orig", "perm")]
        for row in rows:
            print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()
