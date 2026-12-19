#!/usr/bin/env python3
"""Check ordered mapped search on repeated copies of one real snapshot.

The reference runs in a separate process so the scanner's peak RSS does not
include loading the in-memory reference index. Repeated segments measure
logical row scale, not a diverse corpus or an FPSim2 comparison.
"""
import argparse
import hashlib
import json
import shutil
import tempfile
import time
from pathlib import Path

import chematic

try:
    import resource
except ImportError:
    resource = None


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("reference", "scan"))
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--queries", type=Path, required=True)
    parser.add_argument("--query-index", type=int, default=0)
    parser.add_argument("--segment-rows", type=int, required=True)
    parser.add_argument("--segments", type=int, default=10)
    parser.add_argument("--thresholds", type=float, nargs="+", default=[0.7, 1.0])
    parser.add_argument("--limit", type=int, default=10)
    parser.add_argument("--profile", type=int, default=6)
    parser.add_argument("--reserve-bytes", type=int, default=1024**3)
    parser.add_argument("--bind-manifest", action="store_true", help="verify each segment against a digest-bound manifest")
    parser.add_argument("--selected", type=int, nargs="+", help="strictly increasing segment indexes to scan")
    args = parser.parse_args()
    if args.segment_rows <= 0 or args.segments <= 0 or args.limit <= 0 or args.reserve_bytes < 0:
        parser.error("counts and limit must be positive, and reserve must be nonnegative")
    if args.profile != 6:
        parser.error("this check uses the RDKit ECFP4 fingerprint profile 6")
    if args.selected is not None:
        if (any(i < 0 or i >= args.segments for i in args.selected)
                or any(a >= b for a, b in zip(args.selected, args.selected[1:]))):
            parser.error("selected segment indexes must be valid and strictly increasing")
        if not args.bind_manifest:
            parser.error("selection requires --bind-manifest")
    query = json.loads(args.queries.read_text())["queries"][args.query_index]["smiles"]
    fingerprint = chematic.from_smiles(query).rdkit_ecfp4()
    source_hash = sha256(args.snapshot)
    if args.mode == "reference":
        index = chematic.PreparedFingerprintIndex.load_snapshot(
            args.snapshot, max_entries=args.segment_rows, max_metadata_bytes=1 << 34)
        if len(index) != args.segment_rows or index.failed_indices():
            raise ValueError("reference requires one fully accepted segment of the declared size")
        result = {"snapshot_sha256": source_hash, "query": query, "rows": args.segment_rows,
                  "segments": args.segments, "selected_segments": args.selected,
                  "limit": args.limit, "thresholds": {}}
        for threshold in args.thresholds:
            hits = index.search_threshold(query, threshold, k=args.limit)
            repeated = [(row + part * args.segment_rows, score)
                        for part in (args.selected if args.selected is not None else range(args.segments))
                        for row, score in hits]
            result["thresholds"][str(threshold)] = sorted(repeated, key=lambda x: (-x[1], x[0]))[:args.limit]
        args.reference.write_text(json.dumps(result, indent=2) + "\n")
        return

    import chematic.segmented_mapped_snapshot as module
    expected = json.loads(args.reference.read_text())
    if (expected["snapshot_sha256"] != source_hash or expected["query"] != query
            or expected["rows"] != args.segment_rows or expected["segments"] != args.segments
            or expected["limit"] != args.limit or expected.get("selected_segments") != args.selected):
        raise ValueError("reference does not match the selected snapshot, query or dimensions")
    original = module.MappedSnapshot
    free_before_copy = []

    class GuardedMappedSnapshot(original):
        def __init__(self, *values, **options):
            free = shutil.disk_usage(tempfile.gettempdir()).free
            free_before_copy.append(free)
            if free < args.reserve_bytes + args.snapshot.stat().st_size:
                raise RuntimeError("insufficient free disk for the next private snapshot copy")
            super().__init__(*values, **options)

    module.MappedSnapshot = GuardedMappedSnapshot
    if args.bind_manifest:
        record = {"rows": args.segment_rows, "bytes": args.snapshot.stat().st_size, "sha256": source_hash}
        manifest = {"version": 1, "profile": args.profile, "segments": [record.copy() for _ in range(args.segments)]}
        scanner = module.SegmentedMappedSnapshot.from_manifest(
            [args.snapshot] * args.segments, manifest, version=chematic.__version__,
            profile=args.profile, max_metadata_bytes=1 << 34)
    else:
        scanner = module.SegmentedMappedSnapshot(
            [(args.snapshot, args.segment_rows)] * args.segments,
            version=chematic.__version__, profile=args.profile, max_metadata_bytes=1 << 34)
    results = []
    for threshold in args.thresholds:
        start = time.perf_counter()
        hits = scanner.search(fingerprint, threshold=threshold, limit=args.limit, selected_segments=args.selected)
        elapsed = time.perf_counter() - start
        if [list(hit) for hit in hits] != expected["thresholds"][str(threshold)]:
            raise AssertionError(f"top-k differs from reference at {threshold}")
        results.append({"threshold": threshold, "hits": hits, "elapsed_s": elapsed})
    print(json.dumps({"snapshot_sha256": source_hash, "query": query,
                      "logical_rows": args.segment_rows * args.segments,
                      "source_rows": args.segment_rows,
                      "selected_segments": args.selected,
                      "searched_rows": args.segment_rows * (len(args.selected) if args.selected is not None else args.segments),
                      "same_file_repeated": True, "manifest_bound": args.bind_manifest, "results": results,
                      "peak_rss_raw": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss if resource else None,
                      "peak_rss_units": "bytes on macOS, KiB on Linux" if resource else None,
                      "min_free_before_copy": min(free_before_copy),
                      "page_cache": "not cleared"}))


if __name__ == "__main__":
    main()
