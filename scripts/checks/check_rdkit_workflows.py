#!/usr/bin/env python3
"""Run ``rdkit_workflows.WORKFLOWS`` against RDKit and ``chematic.rdkit_compat``.

Each program runs twice; only the import lines differ. A difference or an error
fails the check unless the program is listed in ``KNOWN_DIFFERENCES`` with its
reason, and a listed program that starts agreeing fails too.

    python scripts/checks/check_rdkit_workflows.py
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rdkit_workflows import MOLS, WORKFLOWS  # noqa: E402

KNOWN_DIFFERENCES: dict[str, str] = {}


def run(source: str):
    scope: dict = {"MOLS": list(MOLS)}
    exec(compile(source, "<workflow>", "exec"), scope)
    return scope["result"]


def port(source: str) -> str:
    """The only change between the two runs."""
    return source.replace("from rdkit", "from chematic.rdkit_compat")


def plain(value):
    if isinstance(value, dict):
        return {plain(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if hasattr(value, "item"):
        return value.item()
    return value


def equal(a, b) -> bool:
    if isinstance(a, float) or isinstance(b, float):
        if not (isinstance(a, float) and isinstance(b, float)):
            return False
        return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-6) or (math.isnan(a) and math.isnan(b))
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(equal(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(map(equal, a, b))
    if isinstance(a, bool) or isinstance(b, bool):  # RDKit returns 1 and 0 for some flags
        return isinstance(a, int) and isinstance(b, int) and a == b
    return type(a) is type(b) and a == b


def main() -> int:
    failures = []
    for name, source in WORKFLOWS.items():
        expected = plain(run(source))
        try:
            got = plain(run(port(source)))
            problem = None if equal(expected, got) else f"RDKit {expected!r} != chematic {got!r}"
        except Exception as error:  # report every broken program, not only the first
            problem = f"{type(error).__name__}: {error}"
        if problem and name not in KNOWN_DIFFERENCES:
            failures.append(f"{name}: {problem[:400]}")
        elif not problem and name in KNOWN_DIFFERENCES:
            failures.append(f"{name}: listed as different but agrees; remove the entry")
    for failure in failures:
        print(failure)
    print(f"{len(WORKFLOWS)} workflows, {len(KNOWN_DIFFERENCES)} known differences, "
          f"{len(failures)} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
