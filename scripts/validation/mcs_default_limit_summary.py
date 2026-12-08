#!/usr/bin/env python3
"""Completion rate and run-time percentiles for the MCS default-limit run.

Reads ``<out>/results/rows-<set>.json.gz`` written by
``mcs_rdkit_options_collect.py`` and writes ``<out>/results/timing.json``.
Times are wall-clock seconds of one call in the harness process. A call that
stopped at a limit counts with the time it took to stop, so percentiles over
all calls include the cost of failing. chematic "completed" means it returned
a result proved optimal (no node limit, no time limit, no error); RDKit
"completed" means ``FindMCS`` was not canceled within the first time limit.
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

INCOMPLETE = {"limit", "timeout", "chematic_timeout", "error"}


def pct(values: list[float], q: float) -> float | None:
    """Nearest-rank percentile."""
    if not values:
        return None
    ordered = sorted(values)
    rank = max(1, -(-len(ordered) * q // 100))
    return round(ordered[int(rank) - 1], 4)


def stats(rows: list[dict]) -> dict:
    chem = [r["chematic_s"] for r in rows if "chematic_s" in r]
    rdk = [r["rdkit_s"] for r in rows]
    chem_done = [r for r in rows if r["status"] not in INCOMPLETE]
    rdk_done = [r for r in rows if not (r.get("rdkit_canceled_at_limit") or r["reference_canceled"])]
    both = [r for r in rows if r in chem_done and r in rdk_done]
    out = {
        "comparisons": len(rows),
        "chematic_completed": len(chem_done),
        "rdkit_completed": len(rdk_done),
        "chematic_limit": sum(r["status"] == "limit" for r in rows),
        "chematic_timeout": sum(r["status"] in ("timeout", "chematic_timeout") for r in rows),
        "mismatch": sum(r["status"] == "mismatch" for r in rows),
        "error": sum(r["status"] == "error" for r in rows),
    }
    for name, values in (("chematic_s", chem), ("rdkit_s", rdk)):
        out[name] = {f"p{q}": pct(values, q) for q in (50, 90, 95, 99, 100)}
    out["both_completed"] = len(both)
    out["both_completed_chematic_s"] = {f"p{q}": pct([r["chematic_s"] for r in both], q) for q in (50, 95, 99)}
    out["both_completed_rdkit_s"] = {f"p{q}": pct([r["rdkit_s"] for r in both], q) for q in (50, 95, 99)}
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    results = args.out / "results"
    timing = {}
    for path in sorted(results.glob("rows-*.json.gz")):
        name = path.name.removeprefix("rows-").removesuffix(".json.gz")
        rows = json.loads(gzip.open(path, "rt").read())
        plain = [r for r in rows if not r["config"] and not r["seed_smarts"]]
        options = [r for r in rows if r["config"] or r["seed_smarts"]]
        timing[name] = {"all": stats(rows), "plain": stats(plain), "options": stats(options)}
        for key, value in timing[name].items():
            print(f"{name} {key}: n={value['comparisons']} chematic done={value['chematic_completed']}"
                  f" limit={value['chematic_limit']} rdkit done={value['rdkit_completed']}"
                  f" chematic p95={value['chematic_s']['p95']}s rdkit p95={value['rdkit_s']['p95']}s"
                  f" mismatch={value['mismatch']}")
    (results / "timing.json").write_text(json.dumps(timing, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
