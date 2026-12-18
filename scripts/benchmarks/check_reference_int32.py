#!/usr/bin/env python3
"""Compare int32 and int64 reference arithmetic on saved bit-count arrays."""
import argparse
import gc
import hashlib
import json
import tracemalloc
from pathlib import Path

import numpy as np

from bench_search_scale import THRESHOLDS, expected_mask


def checked_file(directory, hashes, name):
    path = directory / name
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != hashes[name]:
        raise ValueError(f"reference hash mismatch: {name}")
    return path


def baseline(c, pop, query_pop, threshold):
    counts = c.astype(np.int64)
    union = pop.astype(np.int64) + query_pop - counts
    return (counts * 100 >= round(threshold * 100) * union) & (union > 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--hashes", type=Path, required=True)
    args = parser.parse_args()
    hashes = json.loads(args.hashes.read_text())
    pop = np.load(checked_file(args.reference, hashes, "pop.npy"), mmap_mode="r")
    qpop = json.loads(checked_file(args.reference, hashes, "query_pop.json").read_text())
    if pop.dtype != np.uint16 or not qpop:
        raise ValueError("invalid reference population data")
    comparisons = 0
    for i, value in enumerate(qpop):
        counts = np.load(checked_file(args.reference, hashes, f"q{i}.npy"), mmap_mode="r")
        if counts.dtype != np.uint16 or counts.shape != pop.shape or not 0 <= value <= 2048:
            raise ValueError("invalid reference intersection data")
        for threshold in THRESHOLDS:
            old = baseline(counts, pop, value, threshold)
            new = expected_mask(counts, pop, value, threshold)
            if not np.array_equal(old, new):
                raise AssertionError(f"mask differs for query {i} threshold {threshold}")
            c64 = counts.astype(np.int64)
            u64 = pop.astype(np.int64) + value - c64
            c32 = counts.astype(np.int32)
            u32 = pop.astype(np.int32) + value - c32
            if int(((c64 * 100) == round(threshold * 100) * u64).sum()) != int(
                    ((c32 * 100) == round(threshold * 100) * u32).sum()):
                raise AssertionError(f"boundary count differs for query {i} threshold {threshold}")
            comparisons += 1
    counts = np.load(checked_file(args.reference, hashes, "q0.npy"), mmap_mode="r")
    measurements = {}
    for label, fn in (("int64", baseline), ("int32", expected_mask)):
        gc.collect()
        tracemalloc.start()
        mask = fn(counts, pop, qpop[0], 0.7)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        measurements[label] = {"traced_peak_bytes": peak, "hits": int(mask.sum())}
    print(json.dumps({"rows": len(pop), "queries": len(qpop), "thresholds": len(THRESHOLDS),
                      "comparisons": comparisons, "measurements": measurements,
                      "note": "Tracked allocations for one mask; inputs preexisting, not process RSS."}))


if __name__ == "__main__":
    main()
