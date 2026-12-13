#!/usr/bin/env python3
"""Inventory identical Rust function bodies without making equivalence claims.

This is a lexical candidate finder. It does not compare signatures, infer types,
classify generated code or decide whether code should be shared. Comments and
literals remain part of each body. Inline `cfg(test) mod tests` is excluded by
the existing refactor scanner, while other test-only constructs may appear.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.lib.refactor_budget_scanner import (
    FUNCTION_RE,
    find_body_start,
    in_ranges,
    mask_rust,
    matching_brace,
    rust_sources,
    test_module_ranges,
)


def scan(root: Path, minimum_lines: int = 5) -> dict:
    if minimum_lines < 1:
        raise ValueError('minimum_lines must be positive')
    grouped = defaultdict(list)
    sources = rust_sources(root, set())
    functions = 0
    for path in sources:
        text = path.read_text(encoding='utf-8')
        masked = mask_rust(text)
        ignored = test_module_ranges(masked)
        relative = path.relative_to(root).as_posix()
        for match in FUNCTION_RE.finditer(masked):
            if in_ranges(match.start(), ignored):
                continue
            start = find_body_start(masked, match.end())
            end = matching_brace(masked, start) if start is not None else None
            if end is None:
                continue
            functions += 1
            # Preserve all interior bytes, including whitespace in literals.
            body = text[start + 1:end].strip()
            lines = sum(bool(line.strip()) for line in body.splitlines())
            if lines >= minimum_lines:
                grouped[body].append({
                    'path': relative,
                    'line': text.count('\n', 0, match.start()) + 1,
                    'function': match.group(1),
                })
    groups = []
    for body, locations in grouped.items():
        if len(locations) < 2 or len({location['path'] for location in locations}) < 2:
            continue
        normalized = body.encode('utf-8')
        groups.append({
            'body_sha256': hashlib.sha256(normalized).hexdigest(),
            'body_lines': sum(bool(line.strip()) for line in body.splitlines()),
            'locations': sorted(locations, key=lambda row: (row['path'], row['line'])),
        })
    groups.sort(key=lambda group: (-len(group['locations']) * group['body_lines'], group['body_sha256']))
    return {
        'schema_version': 1,
        'minimum_body_lines': minimum_lines,
        'source_files': len(sources),
        'scanned_functions': functions,
        'duplicate_groups': len(groups),
        'groups': groups,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--min-lines', type=int, default=5)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report = scan(args.root.resolve(), args.min_lines)
    output = json.dumps(report, indent=2, ensure_ascii=False) + '\n'
    if args.output:
        args.output.write_text(output, encoding='utf-8')
    else:
        sys.stdout.write(output)


if __name__ == '__main__':
    main()
