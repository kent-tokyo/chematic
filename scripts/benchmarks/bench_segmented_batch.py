#!/usr/bin/env python3
"""Compare repeated and batched exact search on one repeated snapshot.

The same file is used for every logical segment. This measures copy and scan
amortization, not diverse large-dataset performance or cold-start latency.
"""
import argparse
import hashlib
import json
import platform
import shutil
import statistics
import tempfile
import time
from pathlib import Path

import chematic
import chematic.segmented_mapped_snapshot as module


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--rows", type=int, required=True)
    parser.add_argument("--segments", type=int, default=4)
    parser.add_argument("--queries", nargs="+", required=True)
    parser.add_argument("--threshold", type=float, default=0.7)
    parser.add_argument("--limit", type=int, default=10)
    parser.add_argument("--rounds", type=int, default=6)
    parser.add_argument("--reserve-bytes", type=int, default=1024**3)
    args = parser.parse_args()
    if args.rows < 0 or not 1 <= args.segments <= 1000 or not 1 <= args.rounds <= 100:
        parser.error("invalid row, segment or round count")
    if args.reserve_bytes < 0:
        parser.error("reserve-bytes must be nonnegative")
    source_size = args.snapshot.stat().st_size
    original = module.MappedSnapshot

    class GuardedMappedSnapshot(original):
        def __init__(self, *values, **options):
            if shutil.disk_usage(tempfile.gettempdir()).free < args.reserve_bytes + source_size:
                raise RuntimeError("insufficient free disk for a private snapshot copy")
            super().__init__(*values, **options)

    module.MappedSnapshot = GuardedMappedSnapshot
    scanner = module.SegmentedMappedSnapshot(
        [(args.snapshot, args.rows)] * args.segments, version=chematic.__version__, profile=0
    )
    queries = [chematic.from_smiles(text).ecfp4() for text in args.queries]
    samples, expected = [], None
    for iteration in range(args.rounds):
        modes = ("separate", "batch") if iteration % 2 == 0 else ("batch", "separate")
        for mode in modes:
            started = time.perf_counter_ns()
            if mode == "separate":
                hits = [scanner.search(q, threshold=args.threshold, limit=args.limit) for q in queries]
            else:
                hits = scanner.search_many(queries, threshold=args.threshold, limit=args.limit)
            elapsed = (time.perf_counter_ns() - started) / 1_000_000
            digest = hashlib.sha256(json.dumps(hits).encode()).hexdigest()
            if expected is not None and digest != expected:
                raise RuntimeError("search output differs between runs")
            expected = digest
            samples.append({"round": iteration, "mode": mode, "elapsed_ms": elapsed})
    medians = {mode: statistics.median(s["elapsed_ms"] for s in samples if s["mode"] == mode)
               for mode in ("separate", "batch")}
    print(json.dumps({
        "snapshot_sha256": sha256(args.snapshot), "snapshot_bytes": source_size,
        "rows_per_segment": args.rows, "segments": args.segments,
        "same_file_repeated": True, "queries": args.queries, "threshold": args.threshold,
        "limit": args.limit, "output_sha256": expected, "samples": samples,
        "median_ms": medians, "platform": platform.platform(),
        "python": platform.python_version(), "chematic": chematic.__version__,
        "cache": "warm, not cleared",
    }, indent=2))


if __name__ == "__main__":
    main()
