#!/usr/bin/env python3
"""Run ``mcs_rdkit_options_differential.py`` with chematic's defaults.

Differences from that harness (whose code and criteria are reused as is):

- chematic keeps its default search-node limit (1,000,000) and gets a
  separate wall-clock guard (``--chematic-timeout-s``, default 60 s; chematic
  itself has no default time limit);
- the call without options (RDKit's default ``FindMCS`` with
  ``maximizeBonds``) is compared too;
- the chematic time is recorded also when the call stops at the node limit.

All other arguments are passed through unchanged.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mcs_rdkit_options_differential as base  # noqa: E402

CHEMATIC_TIMEOUT_S = 60.0
_last_elapsed: list[float] = []
_run_chematic = base.run_chematic
_compare = base.compare
_configs = base.configs


def run_chematic(smiles, config, seed, _timeout_s):
    started = time.perf_counter()
    try:
        return _run_chematic(smiles, config, seed, CHEMATIC_TIMEOUT_S)
    finally:
        _last_elapsed.append(time.perf_counter() - started)


def compare(smiles, config, timeout_s, reference_timeout_s=0.0):
    _last_elapsed.clear()
    row = _compare(smiles, config, timeout_s, reference_timeout_s)
    if "chematic_s" not in row and _last_elapsed:
        row["chematic_s"] = round(_last_elapsed[-1], 4)
    return row


def configs(n_inputs: int) -> list[dict]:
    return [{}] + _configs(n_inputs)


def main() -> int:
    global CHEMATIC_TIMEOUT_S
    argv = sys.argv[1:]
    if "--chematic-timeout-s" in argv:
        at = argv.index("--chematic-timeout-s")
        CHEMATIC_TIMEOUT_S = float(argv[at + 1])
        del argv[at:at + 2]
    sys.argv = [sys.argv[0], *argv]
    base.run_chematic = run_chematic
    base.compare = compare
    base.configs = configs
    return base.main()


if __name__ == "__main__":
    raise SystemExit(main())
