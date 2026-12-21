#!/usr/bin/env python3
"""Time MOL-to-SMILES on an SDF corpus with a selected installed chematic build.

Run in separate processes for each build, interleaving their order. This is a
warm-cache diagnostic, not a substitute for release-build or cold-cache tests.
"""
import argparse
import hashlib
import json
import platform
import statistics
import time
from pathlib import Path

import chematic


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("corpus", type=Path)
    args = parser.parse_args()
    raw = args.corpus.read_bytes()
    records = [part.lstrip("\r\n") for part in raw.decode("utf-8").split("$$$$") if part.strip()]
    if not records:
        parser.error("corpus has no records")
    outputs, times = [], []
    for number, record in enumerate(records):
        if "M  END" not in record:
            parser.error(f"record {number} has no M  END")
        block = record.split("M  END", 1)[0] + "M  END\n"
        started = time.perf_counter_ns()
        outputs.append(chematic.convert_format(block, "mol", "smiles"))
        times.append((time.perf_counter_ns() - started) / 1_000_000)
    ordered = sorted(times)
    result = {
        "input_sha256": hashlib.sha256(raw).hexdigest(),
        "count": len(records),
        "median_ms": statistics.median(times),
        "p95_ms": ordered[(95 * len(ordered) + 99) // 100 - 1],
        "total_ms": sum(times),
        "output_sha256": hashlib.sha256(json.dumps(outputs).encode()).hexdigest(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "machine": platform.machine(),
    }
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
