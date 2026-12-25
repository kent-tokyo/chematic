#!/usr/bin/env python3
"""Merge LCOV reports from coverage shards and enforce a line-coverage floor.

Every shard builds the same instrumented binaries and runs a disjoint
partition of the tests, so each shard reports the same set of instrumented
lines. Summing the per-line hit counts therefore reproduces the single-run
report exactly: a line is covered when any shard executed it.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path


def parse_lcov(text: str) -> dict[str, dict[int, int]]:
    """Return {source file: {line: hits}} from LCOV text."""
    files: dict[str, dict[int, int]] = {}
    current: dict[int, int] | None = None
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("SF:"):
            current = files.setdefault(line[3:], {})
        elif line.startswith("DA:") and current is not None:
            fields = line[3:].split(",")
            number, hits = int(fields[0]), int(fields[1])
            current[number] = current.get(number, 0) + hits
        elif line == "end_of_record":
            current = None
    return files


def merge(reports: list[dict[str, dict[int, int]]]) -> dict[str, dict[int, int]]:
    merged: dict[str, dict[int, int]] = defaultdict(dict)
    for report in reports:
        for path, lines in report.items():
            target = merged[path]
            for number, hits in lines.items():
                target[number] = target.get(number, 0) + hits
    return dict(merged)


def render_lcov(files: dict[str, dict[int, int]]) -> str:
    out: list[str] = []
    for path in sorted(files):
        lines = files[path]
        out.append("TN:")
        out.append(f"SF:{path}")
        for number in sorted(lines):
            out.append(f"DA:{number},{lines[number]}")
        out.append(f"LF:{len(lines)}")
        out.append(f"LH:{sum(1 for hits in lines.values() if hits > 0)}")
        out.append("end_of_record")
    return "\n".join(out) + "\n"


def totals(files: dict[str, dict[int, int]]) -> tuple[int, int]:
    found = sum(len(lines) for lines in files.values())
    hit = sum(1 for lines in files.values() for hits in lines.values() if hits > 0)
    return found, hit


def percent(hit: int, found: int) -> float:
    return 100.0 * hit / found if found else 100.0


def split_group(
    files: dict[str, dict[int, int]], root: str, prefix: str
) -> tuple[dict[str, dict[int, int]], dict[str, dict[int, int]]]:
    """Split `files` into those under `prefix` (relative to `root`) and the rest."""
    start = f"{root.rstrip('/')}/{prefix}"
    inside = {p: v for p, v in files.items() if p.startswith(start) or p.startswith(prefix)}
    outside = {p: v for p, v in files.items() if p not in inside}
    return inside, outside


def check_floor(files: dict[str, dict[int, int]], floor: float, label: str) -> bool:
    found, hit = totals(files)
    cover = percent(hit, found)
    print(f"{label}: {hit}/{found} lines covered ({cover:.2f}%, floor {floor}%)")
    if cover < floor:
        print(f"{label}: line coverage {cover:.2f}% is below {floor}%", file=sys.stderr)
        return False
    return True


def render_summary(files: dict[str, dict[int, int]], root: str) -> str:
    prefix = root.rstrip("/") + "/"
    rows = []
    for path in sorted(files):
        lines = files[path]
        found = len(lines)
        missed = sum(1 for hits in lines.values() if hits == 0)
        name = path[len(prefix):] if path.startswith(prefix) else path
        rows.append((name, found, missed, percent(found - missed, found)))
    width = max([len("Filename"), *(len(row[0]) for row in rows)])
    out = [f"{'Filename':<{width}}  {'Lines':>8}  {'Missed':>8}  {'Cover':>8}"]
    out.extend(f"{name:<{width}}  {found:>8}  {missed:>8}  {cover:>7.2f}%" for name, found, missed, cover in rows)
    found, hit = totals(files)
    out.append(f"{'TOTAL':<{width}}  {found:>8}  {found - hit:>8}  {percent(hit, found):>7.2f}%")
    return "\n".join(out) + "\n"


def render_uncovered(files: dict[str, dict[int, int]], root: str) -> str:
    prefix = root.rstrip("/") + "/"
    out = ["Uncovered Lines:"]
    for path in sorted(files):
        missed = [str(number) for number, hits in sorted(files[path].items()) if hits == 0]
        if missed:
            name = path[len(prefix):] if path.startswith(prefix) else path
            out.append(f"{name}: {', '.join(missed)}")
    return "\n".join(out) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", nargs="+", type=Path, help="shard LCOV files")
    parser.add_argument("--output", type=Path, required=True, help="merged LCOV path")
    parser.add_argument("--summary", type=Path, help="per-file summary table path")
    parser.add_argument("--uncovered", type=Path, help="per-file uncovered line numbers path")
    parser.add_argument("--root", default=".", help="prefix stripped from paths in the summary")
    parser.add_argument("--fail-under-lines", type=float, help="minimum merged line coverage percent")
    parser.add_argument(
        "--group-floor",
        action="append",
        default=[],
        metavar="PREFIX=PERCENT",
        help="give files under PREFIX their own floor and leave them out of --fail-under-lines",
    )
    args = parser.parse_args(argv)

    merged = merge([parse_lcov(path.read_text()) for path in args.reports])
    args.output.write_text(render_lcov(merged))
    root = str(Path(args.root).resolve())
    if args.summary:
        args.summary.write_text(render_summary(merged, root))
    if args.uncovered:
        args.uncovered.write_text(render_uncovered(merged, root))

    found, hit = totals(merged)
    cover = percent(hit, found)
    print(f"merged {len(args.reports)} reports: {hit}/{found} lines covered ({cover:.2f}%)")
    passed = True
    rest = merged
    for spec in args.group_floor:
        prefix, _, floor = spec.partition("=")
        group, rest = split_group(rest, root, prefix)
        if not group:
            print(f"no coverage data under {prefix}", file=sys.stderr)
            passed = False
            continue
        passed &= check_floor(group, float(floor), prefix)
    if args.fail_under_lines is not None:
        label = "everything else" if args.group_floor else "all files"
        passed &= check_floor(rest, args.fail_under_lines, label)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
