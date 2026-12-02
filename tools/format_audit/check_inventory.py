#!/usr/bin/env python3
"""Check the pinned Open Babel inventory against its recorded evidence."""

from collections import Counter
import csv
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "docs/reference"
INVENTORY = REFERENCE / "openbabel-format-inventory.md"
SNAPSHOT = REFERENCE / "openbabel-321-flags.tsv"
EVIDENCE = ("openbabel-plan-evidence.md", "openbabel-existing-evidence.md")
ROW = re.compile(r"^\| `([^`]+)` \| ([^|]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \|$")


def main():
    rows = {}
    for line in INVENTORY.read_text(encoding="utf-8").splitlines():
        match = ROW.fullmatch(line)
        if not match:
            continue
        ident, _, direction, rust, python, wasm = (part.strip() for part in match.groups())
        if ident in rows:
            raise ValueError(f"duplicate inventory ID: {ident}")
        rows[ident] = (direction, rust, python, wasm)

    with SNAPSHOT.open(encoding="utf-8", newline="") as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != 191 or len(records) != 191:
        raise ValueError("the pinned 3.2.1 inventory and snapshot must each contain 191 IDs")
    seen = set()
    for record in records:
        ident = record["id"]
        if ident in seen or ident not in rows:
            raise ValueError(f"duplicate or unknown snapshot ID: {ident}")
        seen.add(ident)
        bits = (record["readable"], record["writable"])
        direction = {("1", "1"): "read/write", ("1", "0"): "read-only", ("0", "1"): "write-only"}.get(bits)
        if direction is None or direction != rows[ident][0] or not record["object_group"].isdigit():
            raise ValueError(f"invalid or inconsistent flags for {ident}")
    if seen != set(rows):
        raise ValueError("inventory and snapshot IDs differ")

    covered = Counter()
    for name in EVIDENCE:
        path = REFERENCE / name
        text = path.read_text(encoding="utf-8")
        for destination in re.findall(r"\]\(([^)#]+)", text):
            source = re.fullmatch(
                r"https://github\.com/kent-tokyo/chematic/(?:blob|tree)/[0-9a-f]{40}/(.+)",
                destination,
            )
            if source and not (ROOT / source.group(1)).exists():
                raise ValueError(f"{name}: missing source reference {destination}")
            if "://" not in destination and not (path.parent / destination).exists():
                raise ValueError(f"{name}: missing reference {destination}")
        for line in text.splitlines():
            if line.startswith("| `"):
                for ident in re.findall(r"`([^`]+)`", line.split("|")[1]):
                    if ident not in rows:
                        raise ValueError(f"{name}: unknown evidence ID {ident}")
                    covered[ident] += 1
    if any(count != 1 for count in covered.values()):
        raise ValueError("an ID appears in more than one evidence row")
    mapped = {ident for ident, (_, rust, python, wasm) in rows.items() if (rust, python, wasm) != ("unmapped",) * 3}
    if set(covered) != mapped:
        raise ValueError(f"mapped/evidence mismatch: missing={sorted(mapped - set(covered))}, extra={sorted(set(covered) - mapped)}")
    print(f"Open Babel inventory OK: {len(rows)} IDs; {len(mapped)} mapped with evidence pointers; {len(rows) - len(mapped)} unmapped")


if __name__ == "__main__":
    main()
