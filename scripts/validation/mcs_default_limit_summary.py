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
import math
from pathlib import Path

INCOMPLETE = {"limit", "timeout", "chematic_timeout", "error"}
STATUSES = INCOMPLETE | {"match", "rdkit_smaller", "rdkit_timeout", "mismatch"}


def chematic_completed(row):
    if row['status'] == 'timeout':
        return not row['timed_out']
    return row['status'] not in INCOMPLETE


def pct(values: list[float], q: float) -> float | None:
    """Nearest-rank percentile."""
    if not values:
        return None
    ordered = sorted(values)
    rank = max(1, -(-len(ordered) * q // 100))
    return round(ordered[int(rank) - 1], 4)


def stats(rows: list[dict]) -> dict:
    for row in rows:
        if row.get('status') not in STATUSES:
            raise ValueError('unknown MCS outcome')
        if row['status'] == 'timeout' and type(row.get('timed_out')) is not bool:
            raise ValueError('ambiguous chematic timeout status')
        if type(row.get('reference_canceled')) is not bool:
            raise ValueError('invalid RDKit cancellation flag')
        if 'rdkit_canceled_at_limit' in row and type(row['rdkit_canceled_at_limit']) is not bool:
            raise ValueError('invalid RDKit limit flag')
        for key in ('chematic_s', 'rdkit_s'):
            if key not in row and key == 'chematic_s' and not chematic_completed(row):
                continue
            value = row.get(key)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
                raise ValueError(f'invalid MCS timing: {key}')
    chem = [r["chematic_s"] for r in rows if "chematic_s" in r]
    rdk = [r["rdkit_s"] for r in rows]
    chem_done = [r for r in rows if chematic_completed(r)]
    rdk_done = [r for r in rows if not (r.get("rdkit_canceled_at_limit") or r["reference_canceled"])]
    both = [r for r in rows if chematic_completed(r)
            and not (r.get('rdkit_canceled_at_limit') or r['reference_canceled'])]
    out = {
        "comparisons": len(rows),
        "chematic_completed": len(chem_done),
        "rdkit_completed": len(rdk_done),
        "chematic_limit": sum(r["status"] == "limit" for r in rows),
        "chematic_timeout": sum(r['status'] == 'chematic_timeout' or
                                (r['status'] == 'timeout' and r['timed_out']) for r in rows),
        "mismatch": sum(r["status"] == "mismatch" for r in rows),
        "error": sum(r["status"] == "error" for r in rows),
    }
    for name, values in (("chematic_s", chem), ("rdkit_s", rdk)):
        out[name] = {f"p{q}": pct(values, q) for q in (50, 90, 95, 99, 100)}
    out["both_completed"] = len(both)
    out["both_completed_chematic_s"] = {f"p{q}": pct([r["chematic_s"] for r in both], q) for q in (50, 95, 99)}
    out["both_completed_rdkit_s"] = {f"p{q}": pct([r["rdkit_s"] for r in both], q) for q in (50, 95, 99)}
    # Report early stops with their input identity, so node limits can be
    # investigated without treating a partial result as a completed search.
    for name, statuses in (('resource_limit_examples', {'limit'}),
                           ('timeout_examples', {'timeout', 'chematic_timeout'})):
        stopped = [r for r in rows if r['status'] in statuses and not chematic_completed(r)
                   and 'chematic_s' in r]
        stopped.sort(key=lambda r: r['chematic_s'])
        out[name] = [{'row': r.get('row'), 'inputs': r.get('inputs'),
                      'config': r.get('config'), 'seed_smarts': r.get('seed_smarts'),
                      'status': r['status'], 'chematic_s': r['chematic_s'],
                      'rdkit_s': r['rdkit_s']} for r in stopped[:20]]
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    results = args.out / "results"
    timing = {}
    paths = sorted(results.glob("rows-*.json.gz"))
    if not paths:
        parser.error('no MCS result files found')
    for path in paths:
        name = path.name.removeprefix("rows-").removesuffix(".json.gz")
        with gzip.open(path, "rt") as source:
            rows = json.load(source)
        if not isinstance(rows, list) or not rows:
            parser.error(f'no MCS results in {path}')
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
