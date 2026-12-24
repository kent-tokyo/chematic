#!/usr/bin/env python3
"""Keep the CIP Validation Suite result of each release, and gate on it.

``record`` turns the ``items.jsonl`` of the ``candidate`` job in
``isomer-truth-hard.yml`` (run on the release-preparation commit) into
``validation/results/release-stereo-v<version>.json``. ``check`` requires that
file for the version being released, with no flipped or invented
configuration and no fewer correct results than the previous record.
"""

from __future__ import annotations

import argparse
import collections
import json
import re
from pathlib import Path

RESULTS = Path("validation/results")
NAME = re.compile(r"release-stereo-v(\d+)\.(\d+)\.(\d+)\.json\Z")


def path_for(results: Path, version: str) -> Path:
    return results / f"release-stereo-v{version}.json"


def summarize(items: Path) -> dict:
    counts: collections.Counter = collections.Counter()
    for line in items.read_text(encoding="utf-8").splitlines():
        row = json.loads(line)
        if row.get("tool") == "chematic":
            counts[row["outcome"]] += 1
    total = sum(counts.values()) - counts["excluded_input"]
    if total <= 0:
        raise ValueError(f"no chematic results in {items}")
    return {
        "items": total,
        "correct": counts["correct"],
        "stereo_flip": counts["stereo_flip"],
        "false_assignment": counts["false_assignment"],
    }


def previous_record(results: Path, version: str) -> Path | None:
    current = tuple(int(part) for part in version.split("."))
    older = []
    for path in results.glob("release-stereo-v*.json"):
        match = NAME.fullmatch(path.name)
        if match and tuple(map(int, match.groups())) < current:
            older.append((tuple(map(int, match.groups())), path))
    return max(older)[1] if older else None


def check(results: Path, version: str) -> list[str]:
    path = path_for(results, version)
    if not path.is_file():
        return [f"missing {path}: record the isomer-truth-hard candidate run first"]
    record = json.loads(path.read_text(encoding="utf-8"))
    problems = []
    if record.get("version") != version:
        problems.append(f"{path} records version {record.get('version')}")
    if not re.fullmatch(r"[0-9a-f]{40}", str(record.get("source_sha", ""))):
        problems.append(f"{path} has no full source commit SHA")
    for key in ("stereo_flip", "false_assignment"):
        if record.get(key) != 0:
            problems.append(f"{key} is {record.get(key)}, expected 0")
    previous = previous_record(results, version)
    if previous is not None:
        before = json.loads(previous.read_text(encoding="utf-8"))
        if record.get("correct", 0) < before["correct"]:
            problems.append(
                f"correct fell from {before['correct']} ({previous.name}) to {record.get('correct')}"
            )
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    sub = parser.add_subparsers(dest="command", required=True)
    rec = sub.add_parser("record")
    rec.add_argument("--version", required=True)
    rec.add_argument("--items", type=Path, required=True)
    rec.add_argument("--sha", required=True, help="commit the candidate wheel was built from")
    rec.add_argument("--run-url", default="")
    chk = sub.add_parser("check")
    chk.add_argument("--version", required=True)
    args = parser.parse_args(argv)

    if args.command == "record":
        record = {
            "version": args.version,
            "source_sha": args.sha,
            "run_url": args.run_url,
            "suite": "CIP Validation Suite v1.0",
            **summarize(args.items),
        }
        out = path_for(args.results, args.version)
        out.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        print(out)
        return 0

    problems = check(args.results, args.version)
    for problem in problems:
        print(f"release stereo record: {problem}")
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
