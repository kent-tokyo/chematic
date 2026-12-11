#!/usr/bin/env python3
"""Summarize space_group_cod_check JSON lines (see benchmarks/2026-12-11-space-group-cod-check)."""

from __future__ import annotations

import collections
import json
import re
import sys


def main() -> int:
    rows = [json.loads(line) for line in open(sys.argv[1], encoding="utf-8") if line.strip()]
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
    }
    json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), indent=1)
    print(json.dumps({k: out[k] for k in ("files", "status", "refusal_kinds")}, indent=1))
    for r in out["different"][:50]:
        print("DIFFERENT", json.dumps(r))
    return 1 if out["different"] or out["errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
