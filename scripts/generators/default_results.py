#!/usr/bin/env python3
"""Pin the results of chematic's default calls on a fixed set of molecules.

    python scripts/generators/default_results.py --check
    python scripts/generators/default_results.py --reason "why they changed"

``--check`` fails when a default result differs from the pinned one. A change
is only recorded together with a reason, which stays in the file, so that a
release cannot change a result unnoticed. See "Result stability" in
docs/reference/upgrading.md.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import chematic

FIXTURES = Path(__file__).resolve().parents[2] / "crates/chematic-py/tests/fixtures"
MOLECULES = FIXTURES / "default_results_molecules.smi"
PINNED = FIXTURES / "default_results.json"


def _number(value: float) -> float:
    return round(value, 6)


def _bits(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()[:16]


def _short(value) -> str:
    return hashlib.sha256(repr(value).encode()).hexdigest()[:8]


CALLS = {
    "smiles": lambda m: m.smiles,
    "formula": lambda m: m.formula,
    "mw": lambda m: _number(m.mw),
    "logp": lambda m: _number(m.logp),
    "tpsa": lambda m: _number(m.tpsa),
    "sa_score": lambda m: _number(m.sa_score),
    "standard_inchikey": lambda m: m.standard_inchikey,
    "canonical_tautomer": lambda m: m.canonical_tautomer().smiles,
    "fragment_parent": lambda m: m.fragment_parent().smiles,
    "charge_parent": lambda m: m.charge_parent().smiles,
    "standardize": lambda m: m.standardize().smiles,
    "ecfp4": lambda m: _bits(m.ecfp4()),
    "ecfp6": lambda m: _bits(m.ecfp6()),
    "fcfp4": lambda m: _bits(m.fcfp4()),
    "maccs": lambda m: _bits(m.maccs()),
}


def results(smiles: str) -> dict:
    """The value of every call, or the name of the error it raised."""
    try:
        mol = chematic.from_smiles(smiles)
    except Exception as error:  # a refusal is a result too
        return dict.fromkeys(CALLS, f"!{type(error).__name__}")
    out = {}
    for name, call in CALLS.items():
        try:
            out[name] = call(mol)
        except Exception as error:
            out[name] = f"!{type(error).__name__}"
    return out


def packed(values: dict) -> str:
    """One short hash per call, in the order of :data:`CALLS`."""
    return " ".join(_short(values[name]) for name in CALLS)


def current() -> dict[str, str]:
    return {s: packed(results(s)) for s in MOLECULES.read_text(encoding="utf-8").split()}


def digest(values: dict) -> str:
    text = json.dumps(values, sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()


def differences(pinned: dict, now: dict) -> list[str]:
    """One line per changed call, with the value the installed version gives."""
    out = []
    for smiles in sorted(set(pinned) | set(now)):
        old, new = pinned.get(smiles), now.get(smiles)
        if old == new:
            continue
        if old is None or new is None:
            out.append(f"{smiles}: {'not pinned' if old is None else 'no longer in the set'}")
            continue
        values = results(smiles)
        out += [
            f"{smiles}: {name} is now {values[name]!r}"
            for name, a, b in zip(CALLS, old.split(), new.split())
            if a != b
        ]
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--reason", help="record the current results with this reason")
    args = parser.parse_args(argv)
    now = current()
    if args.check:
        data = json.loads(PINNED.read_text(encoding="utf-8"))
        changed = differences(data["results"], now)
        if changed:
            print("default results changed:\n  " + "\n  ".join(changed))
            return 1
        if data["changes"][-1]["digest"] != digest(data["results"]):
            print(f"{PINNED.name} was edited by hand; record it with --reason")
            return 1
        return 0
    if not args.reason.strip():
        parser.error("--reason must say why the results changed")
    changes = json.loads(PINNED.read_text(encoding="utf-8"))["changes"] if PINNED.exists() else []
    changes.append({"version": chematic.__version__, "reason": args.reason, "digest": digest(now)})
    PINNED.write_text(
        json.dumps({"changes": changes, "fields": list(CALLS), "results": now}, indent=1, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
