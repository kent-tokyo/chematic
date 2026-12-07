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
from collections import Counter, defaultdict
from pathlib import Path

STATUSES = ["match", "rdkit_smaller", "rdkit_timeout", "mismatch", "error",
            "timeout", "chematic_timeout", "limit"]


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

    results = args.out / "results"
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
            key = json.dumps(row["config"], sort_keys=True) + (" +seed" if row["seed_smarts"] else "")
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
            "comparisons": len(rows),
            "status": {key: status[key] for key in STATUSES if status[key]},
            "by_config": {key: dict(value) for key, value in sorted(by_config.items())},
        }
        counts = " ".join(f"{key}={status[key]}" for key in STATUSES)
        print(f"{name}: {len(rows)} comparisons {counts}")
    summary_path.write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
