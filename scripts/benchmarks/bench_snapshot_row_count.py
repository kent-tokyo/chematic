#!/usr/bin/env python3
"""Compare Python allocations when counting rows in validated metadata.

Only metadata parsing is measured, not snapshot integrity validation, native
allocations, complete search, process RSS, or filesystem cache behavior.
"""
import argparse
import gc
import json
import time
import tracemalloc

from chematic.chematic import _parse_mapped_metadata
from chematic.mapped_snapshot import _failed_rows_from_validated_metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot")
    parser.add_argument("--max-entries", type=int, required=True)
    parser.add_argument("--max-metadata-bytes", type=int, default=64 * 1024 * 1024)
    args = parser.parse_args()
    if args.max_entries < 0 or args.max_metadata_bytes < 0:
        parser.error("limits must be nonnegative")
    with open(args.snapshot, "rb") as stream:
        if stream.read(8) not in (b"CHPYIDX2", b"CHPYIDX3"):
            raise ValueError("expected a split Python snapshot")
        length = int.from_bytes(stream.read(8), "little")
        if length > args.max_metadata_bytes:
            raise ValueError("metadata exceeds limit")
        raw = stream.read(length)
        if len(raw) != length:
            raise ValueError("truncated metadata")
    # Schema, sorted/disjoint mappings and accepted-row limit must be checked
    # before using the fast count helper on these bytes.
    packed, _, _ = _parse_mapped_metadata(raw, args.max_entries)
    accepted = len(packed) // 8
    del packed
    results = []
    for method in ("full-json", "validated-count"):
        gc.collect()
        tracemalloc.start()
        start = time.perf_counter()
        if method == "full-json":
            metadata = json.loads(raw)
            total = len(metadata["original_indices"]) + len(metadata["failed_indices"])
            del metadata
        else:
            total = accepted + _failed_rows_from_validated_metadata(raw)
        elapsed = time.perf_counter() - start
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        results.append({"method": method, "input_rows": total,
                        "elapsed_s": elapsed, "traced_peak_bytes": peak})
    if results[0]["input_rows"] != results[1]["input_rows"]:
        raise AssertionError("row counts differ")
    print(json.dumps({"metadata_bytes": len(raw), "accepted_rows": accepted,
                      "results": results, "runs": 1}))


if __name__ == "__main__":
    main()
