#!/usr/bin/env python3
"""Summarize space_group_cod_check JSON lines (see benchmarks/2026-12-11-space-group-cod-check)."""

from __future__ import annotations

import collections
import argparse
import json
import os
from pathlib import Path
import re
import sys


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if (args.input.resolve() == args.output.resolve()
            or (args.output.exists() and os.path.samefile(args.input, args.output))):
        parser.error('input and output must be distinct files')
    with args.input.open(encoding='utf-8') as source:
        rows = [json.loads(line) for line in source if line.strip()]
    if not rows:
        parser.error('no result rows')
    allowed = {'equal', 'different', 'table-no-group', 'table-refused', 'explicit-error', 'reference-incomplete'}
    for row in rows:
        if not isinstance(row, dict) or not isinstance(row.get('file'), str) or not row['file']:
            parser.error('invalid result file identity')
        if 'status' in row and row['status'] not in allowed:
            parser.error('unknown result status')
        if (row.get('status') in ('table-refused', 'explicit-error') or 'status' not in row) and not isinstance(row.get('error'), str):
            parser.error('missing error detail')
    status = collections.Counter(r.get("status", "error") for r in rows)
    refused = collections.Counter()
    for r in rows:
        if r.get("status") == "table-refused":
            refused[re.sub(r"'[^']*'", "'…'", r["error"]).split(":")[0]] += 1
    out = {
        "files": len(rows),
        "status": dict(status),
        "refusal_kinds": dict(refused),
        "different": [r for r in rows if r.get("status") == "different"],
        "refused": [r for r in rows if r.get("status") == "table-refused"],
        "errors": [r for r in rows if "status" not in r],
        "reference_incomplete": [r for r in rows if r.get("status") == "reference-incomplete"],
    }
    with args.output.open('w', encoding='utf-8') as output:
        json.dump(out, output, indent=1)
    print(json.dumps({k: out[k] for k in ("files", "status", "refusal_kinds")}, indent=1))
    for r in out["different"][:50]:
        print("DIFFERENT", json.dumps(r))
    return 1 if out["different"] or out["errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
