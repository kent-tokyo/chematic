#!/usr/bin/env python3
"""Check, or regenerate, the index of benchmark records.

Without arguments, verify that every record under ``benchmarks/`` is linked
from the README, the inventory (``archive-index.md``) or an ``entries/`` row,
that every raw data file is mentioned by a record, and that local links in the
index files resolve.

With ``--write``, rebuild the inventory from the records' own titles and remove
the ``entries/`` rows it replaces. Release preparation runs this.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from urllib.parse import unquote


ROOT = Path(__file__).resolve().parents[2]
RECORD_NAMES = ("README.md", "RESULTS.md", "RESULT.md", "PROTOCOL.md")
LINK_PATTERN = re.compile(r"\[[^\]]+\]\(([^)]+)\)")
DATE_PATTERN = re.compile(r"(\d{4}-\d{2})-\d{2}-(.+)")
DATA_SUFFIXES = (".json", ".json.gz", ".csv")
IGNORED_DIRECTORIES = {"entries", "fixtures"}

INVENTORY_HEADER = """\
# Benchmark record inventory

Every retained record, newest first. This file is generated from the records'
own titles by `python3 scripts/checks/check_benchmark_index.py --write`; do not
edit it by hand. For current results start with the [README](README.md).

A record describes the version, corpus and host it names. It is not evidence
about later releases.
"""


class Index:
    def __init__(self, root: Path) -> None:
        self.root = root
        self.benchmarks = root / "benchmarks"
        self.docs_records = root / "docs" / "benchmarks"
        self.readme = self.benchmarks / "README.md"
        self.inventory = self.benchmarks / "archive-index.md"
        self.entries = self.benchmarks / "entries"

    def entry_files(self) -> list[Path]:
        if not self.entries.is_dir():
            return []
        return sorted(p for p in self.entries.glob("*.md") if p.name != "README.md")

    def index_files(self) -> list[Path]:
        return [self.readme, self.inventory, *self.entry_files()]

    def records(self) -> list[Path]:
        """The main document of every record, as a file or in a directory."""
        found: list[Path] = []
        for base in (self.benchmarks, self.docs_records):
            if not base.is_dir():
                continue
            for path in base.iterdir():
                if path.is_file():
                    if path.suffix == ".md" and path not in (self.readme, self.inventory):
                        found.append(path)
                elif path.name not in IGNORED_DIRECTORIES:
                    main = next(
                        (path / n for n in RECORD_NAMES if (path / n).is_file()), None
                    )
                    if main is not None:
                        found.append(main)
        return sorted(found)

    def orphan_data(self) -> list[Path]:
        """Root-level data files and undocumented directories no record names."""
        documented = {p.parent for p in self.records()}
        text = "\n".join(
            p.read_text(encoding="utf-8") for p in sorted(self.benchmarks.rglob("*.md"))
            if p != self.inventory
        )
        candidates = [
            p
            for p in self.benchmarks.iterdir()
            if (p.is_file() and p.name.endswith(DATA_SUFFIXES))
            or (p.is_dir() and p.name not in IGNORED_DIRECTORIES and p not in documented)
        ]
        return sorted(p for p in candidates if p.name not in text)


def local_links(index: Path) -> list[tuple[str, Path]]:
    links = []
    for raw in LINK_PATTERN.findall(index.read_text(encoding="utf-8")):
        target = raw.strip().split(None, 1)[0]
        path = target.split("#", 1)[0]
        if path and not target.startswith(("https://", "http://", "mailto:")):
            links.append((target, (index.parent / unquote(path)).resolve()))
    return links


def check(index: Index) -> list[str]:
    errors: list[str] = []
    linked: set[Path] = set()
    for file in index.index_files():
        for target, resolved in local_links(file):
            if resolved.exists():
                linked.add(resolved)
            else:
                errors.append(f"{file.name}: broken local link: {target}")
    for file in index.entry_files():
        if file.read_text(encoding="utf-8").startswith("#"):
            errors.append(
                f"entries/{file.name}: holds a full record; put the record in "
                "benchmarks/ and only its index row here"
            )
    for record in index.records():
        if record.resolve() not in linked:
            errors.append(f"unindexed benchmark record: {record.relative_to(index.root)}")
    for data in index.orphan_data():
        if data.resolve() not in linked:
            errors.append(f"data that no record names: {data.relative_to(index.root)}")
    return errors


def record_stem(record: Path) -> str:
    return record.parent.name if record.name in RECORD_NAMES else record.stem


def record_title(record: Path) -> str:
    title = record_stem(record)
    for line in record.read_text(encoding="utf-8").splitlines():
        if line.startswith("# "):
            title = line[2:].strip()
            break
    title = re.sub(r"\s*\(\d{4}-\d{2}-\d{2}\)$", "", title)
    title = re.sub(r"^\d{4}-\d{2}-\d{2}:?\s*", "", title)
    title = LINK_PATTERN.sub(lambda m: m.group(0)[1:].split("]", 1)[0], title)
    return title.replace("[", "\\[").replace("]", "\\]")


def render_inventory(index: Index) -> str:
    groups: dict[str, list[tuple[str, str]]] = {}
    for record in index.records():
        stem = record_stem(record)
        match = DATE_PATTERN.fullmatch(stem)
        month = match.group(1) if match else "Undated"
        base = "" if record.is_relative_to(index.benchmarks) else "../docs/benchmarks/"
        root = index.benchmarks if not base else index.docs_records
        link = base + record.relative_to(root).as_posix()
        day = f"{stem[:10]}: " if match else ""
        groups.setdefault(month, []).append(
            (stem, f"- {day}[{record_title(record)}]({link})")
        )
    parts = [INVENTORY_HEADER]
    dated = sorted((m for m in groups if m != "Undated"), reverse=True)
    for month in [*dated, *(["Undated"] if "Undated" in groups else [])]:
        rows = sorted(groups[month], key=lambda row: row[0])
        rows.sort(key=lambda row: row[0][:10], reverse=True)
        parts.append(f"\n## {month}\n\n" + "\n".join(line for _, line in rows) + "\n")
    orphans = index.orphan_data()
    if orphans:
        rows = [f"- [{p.name}]({p.name}{'/' if p.is_dir() else ''})" for p in orphans]
        parts.append(
            "\n## Data without its own record\n\n"
            "Raw results that no record in this directory names.\n\n"
            + "\n".join(rows) + "\n"
        )
    return "".join(parts)


def main(argv: list[str] | None = None, root: Path = ROOT) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--write",
        action="store_true",
        help="regenerate archive-index.md and remove the entries/ rows it replaces",
    )
    args = parser.parse_args(argv)
    index = Index(root)
    if args.write:
        misplaced = [e for e in check(index) if "holds a full record" in e]
        if misplaced:
            print("\n".join(misplaced), file=sys.stderr)
            return 1
        for entry in index.entry_files():
            entry.unlink()
        index.inventory.write_text(render_inventory(index), encoding="utf-8")
    errors = check(index)
    if errors:
        print("Benchmark index consistency failures:", file=sys.stderr)
        print("\n".join(errors), file=sys.stderr)
        return 1
    print(f"Benchmark index consistency OK: {len(index.records())} records indexed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
