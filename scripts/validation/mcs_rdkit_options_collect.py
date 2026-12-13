#!/usr/bin/env python3
"""Merge chunk outputs of ``mcs_rdkit_options_differential.py`` per set.

Writes ``<out>/results/rows-<set>.json.gz`` and ``<out>/results/summary.json``
(existing sets in ``summary.json`` are kept, re-run sets are replaced) and
prints one line of status counts per set.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

STATUSES = ["match", "rdkit_smaller", "rdkit_timeout", "mismatch", "error",
            "timeout", "chematic_timeout", "limit", "unavailable", "unverified"]


CONDITIONS = ("schema_version", "corpus_sha256", "chematic", "rdkit", "timeout_s", "reference_timeout_s",
              "max_search_nodes", "pair_step", "group_step", "group_size")


def validate_parts(name, parts):
    """Validate all chunk provenance and identities before writing any output."""
    if not re.fullmatch(r"[A-Za-z0-9_-]+", name) or not parts:
        raise ValueError("invalid set name or empty chunks")
    first = parts[0]
    for key in ("corpus", "corpus_sha256", "chematic", "rdkit", "timeout_s"):
        if key not in first:
            raise ValueError(f"missing required provenance: {key}")
    if (not all(isinstance(first[key], str) and first[key] for key in ("corpus", "chematic", "rdkit"))
            or not isinstance(first["corpus_sha256"], str)
            or re.fullmatch(r"[0-9a-f]{64}", first["corpus_sha256"]) is None
            or isinstance(first["timeout_s"], bool)
            or not isinstance(first["timeout_s"], (int, float))
            or not math.isfinite(first["timeout_s"]) or first["timeout_s"] <= 0):
        raise ValueError(f"invalid provenance for {name}")
    expected = {key: first.get(key) for key in CONDITIONS}
    seen = set()
    ranges = []
    for part in parts:
        if any(part.get(key) != value for key, value in expected.items()):
            raise ValueError(f"inconsistent comparison conditions for {name}")
        span = part.get("rows_range")
        if (not isinstance(span, list) or len(span) != 2
                or any(type(x) is not int for x in span) or span[0] < 0 or span[0] >= span[1]):
            raise ValueError(f"invalid row range for {name}")
        ranges.append(tuple(span))
        rows = part.get("rows")
        if (not isinstance(rows, list) or type(part.get("runs", len(rows))) is not int
                or part.get("runs", len(rows)) != len(rows)):
            raise ValueError(f"invalid row count for {name}")
        if not isinstance(part.get("excluded_blocks", []), list):
            raise ValueError(f"invalid exclusions for {name}")
        for row in rows:
            if (not isinstance(row, dict) or row.get("status") not in STATUSES
                    or type(row.get("row")) is not int or not span[0] <= row["row"] < span[1]
                    or not isinstance(row.get("config"), dict) or "seed_smarts" not in row):
                raise ValueError(f"invalid comparison row for {name}")
            seed = row.get("seed_requested", bool(row["seed_smarts"]))
            if type(seed) is not bool:
                raise ValueError(f"invalid seed flag for {name}")
            identity = (row["row"], json.dumps(row["config"], sort_keys=True), seed)
            if identity in seen:
                raise ValueError(f"duplicate comparison for {name}")
            seen.add(identity)
        if part.get("schema_version") not in (None, 2):
            raise ValueError(f"unsupported schema version for {name}")
        expected_comparisons = (len(rows) if part.get("schema_version") is None else
                                sum(row["status"] not in ("unavailable", "error", "limit") for row in rows))
        if type(part.get("comparisons")) is not int or part["comparisons"] != expected_comparisons:
            raise ValueError(f"comparison count mismatch for {name}")
    ranges.sort()
    for previous, current in zip(ranges, ranges[1:]):
        if current[0] < previous[1]:
            raise ValueError(f"overlapping row ranges for {name}")
    return [[previous[1], current[0]] for previous, current in zip(ranges, ranges[1:])
            if current[0] > previous[1]]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("artifacts", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--wheel-source", type=Path)
    args = parser.parse_args()

    chunks = defaultdict(list)
    for path in sorted(args.artifacts.glob("chunk-*/chunk-*.json")):
        name = path.stem.removeprefix("chunk-").rsplit("-", 2)[0]
        chunks[name].append(json.loads(path.read_text()))

    if not chunks:
        raise ValueError("no chunk artifacts found")
    gaps = {name: validate_parts(name, parts) for name, parts in chunks.items()}
    results = args.out / "results"
    input_paths = [path for path in args.artifacts.glob("chunk-*/chunk-*.json")]
    if args.wheel_source:
        input_paths.append(args.wheel_source)
    output_paths = [results / "summary.json"] + [results / f"rows-{name}.json.gz" for name in chunks]
    for output in output_paths:
        for source_path in input_paths:
            if output.resolve() == source_path.resolve() or (output.exists() and source_path.exists() and output.samefile(source_path)):
                raise ValueError("output aliases an input artifact")
    results.mkdir(parents=True, exist_ok=True)
    summary_path = results / "summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    source = args.wheel_source.read_text().strip() if args.wheel_source else None
    for name, parts in sorted(chunks.items()):
        parts.sort(key=lambda part: part["rows_range"][0])
        rows = [row for part in parts for row in part["rows"]]
        with gzip.open(results / f"rows-{name}.json.gz", "wt") as handle:
            json.dump(rows, handle, separators=(",", ":"))
        status = Counter(row["status"] for row in rows)
        by_config: dict[str, Counter] = defaultdict(Counter)
        for row in rows:
            key = json.dumps(row["config"], sort_keys=True) + (" +seed" if row.get("seed_requested", bool(row["seed_smarts"])) else "")
            by_config[key][row["status"]] += 1
        first = parts[0]
        summary[name] = {
            "corpus": first["corpus"],
            "corpus_sha256": first["corpus_sha256"],
            "rows_ranges": [part["rows_range"] for part in parts],
            "chematic": first["chematic"],
            "chematic_source": source,
            "rdkit": first["rdkit"],
            "timeout_s": first["timeout_s"],
            "reference_timeout_s": first.get("reference_timeout_s"),
            "max_search_nodes": first.get("max_search_nodes"),
            "comparisons": sum(row["status"] not in ("unavailable", "error", "limit") for row in rows),
            "runs": len(rows),
            "definitive_results": sum(row["status"] in ("match", "rdkit_smaller", "mismatch") for row in rows),
            "excluded_blocks": sum(len(part.get("excluded_blocks", [])) for part in parts),
            "range_gaps": gaps[name],
            "status": {key: status[key] for key in STATUSES if status[key]},
            "by_config": {key: dict(value) for key, value in sorted(by_config.items())},
        }
        counts = " ".join(f"{key}={status[key]}" for key in STATUSES)
        comparisons = sum(row["status"] not in ("unavailable", "error", "limit") for row in rows)
        print(f"{name}: {comparisons} comparisons, {len(rows)} runs {counts}")
    summary_path.write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    return 1 if any(not entry.get("definitive_results", 0) for name, entry in summary.items() if name in chunks) else 0


if __name__ == "__main__":
    raise SystemExit(main())
