#!/usr/bin/env python3
"""Compare persistent-index top-k results to the prepared integer referee.

Use a dataset produced by bench_search_scale.py prepare/referee/build. This
worker does not drop the operating system page cache; timings are warm-cache
observations and include fingerprinting, search and Python result creation.
"""
import argparse
import hashlib
import json
import math
import os
import platform
import resource
import statistics
import sys
import time
from pathlib import Path

import numpy as np
import chematic

THRESHOLDS = (0.3, 0.5, 0.7, 0.9, 0.99, 1.0)


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def peak_rss_kib():
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value // 1024 if sys.platform == "darwin" else value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--k", type=int, default=10)
    args = parser.parse_args()
    if args.k < 1:
        parser.error("k must be positive")
    dataset = json.loads((args.out / "queries.json").read_text())
    queries, meta = dataset["queries"], dataset["meta"]
    n = meta["db_rows"]
    qpop = json.loads((args.out / "ref" / "query_pop.json").read_text())
    pop = np.load(args.out / "ref" / "pop.npy").astype(np.int32)
    t = time.perf_counter()
    index = chematic.PreparedFingerprintIndex.load_snapshot(args.snapshot, max_entries=n, max_metadata_bytes=1 << 34)
    load_s = time.perf_counter() - t
    if len(index) != n:
        raise ValueError("snapshot count differs from reference")
    for query in queries[:3]:
        index.search_threshold(query["smiles"], 0.7, k=args.k)
    results = []
    for i, query in enumerate(queries):
        c = np.load(args.out / "ref" / f"q{i}.npy").astype(np.int32)
        union = pop + qpop[i] - c
        for threshold in THRESHOLDS:
            ids = np.flatnonzero((c * 100 >= round(threshold * 100) * union) & (union > 0))
            scores = c[ids].astype(np.float64) / union[ids]
            order = np.lexsort((ids, -scores))[:args.k]
            expected_ids = ids[order].tolist()
            expected_scores = scores[order].tolist()
            t = time.perf_counter()
            hits = index.search_threshold(query["smiles"], threshold, k=args.k)
            elapsed = (time.perf_counter() - t) * 1000
            got_ids = [int(hit[0]) for hit in hits]
            scores_match = len(hits) == len(expected_scores) and all(abs(float(hit[1]) - score) <= 1e-12 for hit, score in zip(hits, expected_scores))
            results.append({"query": i, "threshold": threshold, "ms": elapsed,
                            "count": len(hits), "ids_match": got_ids == expected_ids,
                            "scores_match": scores_match})
    summary = {}
    for threshold in THRESHOLDS:
        rows = [r for r in results if r["threshold"] == threshold]
        timings = sorted(r["ms"] for r in rows)
        summary[str(threshold)] = {"median_ms": statistics.median(timings),
            "p95_ms": timings[max(0, math.ceil(len(timings) * 0.95) - 1)],
            "id_mismatches": sum(not r["ids_match"] for r in rows),
            "score_mismatches": sum(not r["scores_match"] for r in rows)}
    output = {"version": chematic.__version__, "module": chematic.__file__,
              "python": platform.python_version(), "platform": platform.platform(),
              "cpu_count": os.cpu_count(), "rows": n, "queries": len(queries),
              "k": args.k, "db_sha256": meta["db_sha256"],
              "snapshot_bytes": args.snapshot.stat().st_size,
              "snapshot_sha256": sha256_file(args.snapshot), "load_s": load_s,
              "peak_rss_kib": peak_rss_kib(), "page_cache_dropped": False,
              "summary": summary, "results": results}
    print(json.dumps(output, allow_nan=False))


if __name__ == "__main__":
    main()
