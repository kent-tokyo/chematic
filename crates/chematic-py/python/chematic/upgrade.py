"""Check stored results against the installed version, and select old defaults.

    python -m chematic.upgrade check data.csv --tpsa-column tpsa \\
        --canonical-column canonical_smiles --output report.csv
    python -m chematic.upgrade rebuild-index data.csv --fingerprint ecfp4 \\
        --output library.cidx

``check`` recomputes each named column from the SMILES column and writes one
report row per input row. It never changes the input file. Exit status: 0 if
nothing differs, 1 if some row differs or cannot be read, 2 for a usage error.

``profile("1.4.0")`` returns the functions that reproduce a 1.4.0 default.
"""

from __future__ import annotations

import argparse
import csv
import sys
from typing import Callable

import chematic

#: column option name -> (kind, how the current release computes the value)
CHECKS: dict[str, tuple[str, Callable]] = {
    "canonical": ("text", lambda m: m.smiles),
    "tpsa": ("number", lambda m: m.tpsa),
    "mw": ("number", lambda m: m.mw),
    "logp": ("number", lambda m: m.logp),
    "sa": ("number", lambda m: m.sa_score),
    "inchikey": ("text", lambda m: m.standard_inchikey),
    "tautomer": ("text", lambda m: m.canonical_tautomer().smiles),
    "fragment-parent": ("text", lambda m: m.fragment_parent().smiles),
    "charge-parent": ("text", lambda m: m.charge_parent().smiles),
}

#: Values a stored column may also match: what the release before computed.
PREVIOUS: dict[str, Callable] = {
    "tpsa": lambda m: m.tpsa_including_s_and_p,
    "tautomer": lambda m: m.native_canonical_tautomer().smiles,
    "fragment-parent": lambda m: m.native_fragment_parent().smiles,
    "charge-parent": lambda m: m.native_charge_parent().smiles,
    "sa": lambda m: m.approximate_sa_score,
}

_PROFILE_140: dict[str, Callable] = {
    "tpsa": PREVIOUS["tpsa"],
    "canonical_tautomer": lambda m: m.native_canonical_tautomer(),
    "fragment_parent": lambda m: m.native_fragment_parent(),
    "charge_parent": lambda m: m.native_charge_parent(),
    "generate_3d": lambda m: m.generate_3d_dreiding(),
}

#: Results of each release that no call reproduces today.
NOT_REPRODUCIBLE = {
    "1.4.0": (
        "mw of isotope-labelled molecules",
        "fingerprints of SDF, Mol block and Kekulé SMILES input",
        "canonical SMILES of some partly specified dienes",
    ),
    "1.4.1": ("generate_3d of molecules that ETKDG embeds only from random coordinates",),
}

#: Calls that differ from the current ones, per release.
_PROFILES: dict[str, dict[str, Callable]] = {"1.4.0": _PROFILE_140, "1.4.1": {}}


def profile(version: str) -> dict[str, Callable]:
    """Functions of a ``chematic.Mol`` giving the defaults of ``version``.

    ``"1.4.0"`` and ``"1.4.1"`` are known. :data:`NOT_REPRODUCIBLE` lists what
    they cannot give. A SMARTS query of 1.4.0 is the current one with
    ``use_chirality=False``. 1.4.1 has the current defaults, so its profile is
    empty.
    """
    if version not in _PROFILES:
        raise ValueError(f"unknown profile {version!r}; known: {', '.join(_PROFILES)}")
    return dict(_PROFILES[version])


def _equal(kind: str, stored: str, value, tolerance: float) -> bool:
    if kind == "text":
        return stored == value
    return abs(float(stored) - value) <= tolerance


def check_row(smiles: str, stored: dict[str, str], tolerance: float = 1e-3) -> dict:
    """Compare the stored values of one row; keys of ``stored`` are in :data:`CHECKS`."""
    out: dict = {"smiles": smiles, "status": "ok"}
    try:
        mol = chematic.from_smiles(smiles)
    except Exception as error:  # any reader error makes the row unverifiable
        out["status"] = f"unreadable SMILES: {error}"
        return out
    for name, old in stored.items():
        kind, compute = CHECKS[name]
        key = name.replace("-", "_")
        out[f"{key}_stored"] = old
        try:
            new = compute(mol)
            same = _equal(kind, old, new, tolerance)
            previous = PREVIOUS.get(name)
            out[key] = new
            out[f"{key}_changed"] = not same
            if not same and previous is not None:
                out[f"{key}_is_previous_default"] = _equal(kind, old, previous(mol), tolerance)
        except ValueError as error:
            out["status"] = f"cannot check {name}: {error}"
    return out


def _read(path: str, columns: list[str]) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in columns if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"no column named {', '.join(missing)} in {path}")
        return list(reader)


def _check(args, parser) -> int:
    wanted = {n: getattr(args, f"{n.replace('-', '_')}_column") for n in CHECKS}
    wanted = {n: c for n, c in wanted.items() if c}
    if not wanted:
        parser.error("give at least one --*-column to check")
    rows = _read(args.input, [args.smiles_column, *wanted.values()])
    report = []
    for number, row in enumerate(rows, start=2):  # line 1 is the header
        result = check_row(
            row[args.smiles_column], {n: row[c] for n, c in wanted.items()}, args.tolerance
        )
        result["row"] = number
        report.append(result)
    fields = ["row", "smiles", "status"]
    for name in wanted:
        key = name.replace("-", "_")
        fields += [f"{key}_stored", key, f"{key}_changed"]
        if name in PREVIOUS:
            fields.append(f"{key}_is_previous_default")
    out = open(args.output, "w", newline="", encoding="utf-8") if args.output else sys.stdout
    try:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(report)
    finally:
        if args.output:
            out.close()
    changed = {
        name: sum(bool(r.get(f"{name.replace('-', '_')}_changed")) for r in report)
        for name in wanted
    }
    unread = sum(r["status"] != "ok" for r in report)
    print(
        f"{len(report)} rows: "
        + ", ".join(f"{count} {name} differ" for name, count in changed.items())
        + f", {unread} could not be checked",
        file=sys.stderr,
    )
    return 1 if unread or any(changed.values()) else 0


def _rebuild(args) -> int:
    rows = [row[args.smiles_column] for row in _read(args.input, [args.smiles_column])]
    index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp=args.fingerprint)
    index.save_snapshot(args.output)
    failed = list(index.failed_indices())
    print(
        f"wrote {args.output}: {len(rows) - len(failed)} of {len(rows)} rows",
        file=sys.stderr,
    )
    for i in failed:
        print(f"line {i + 2}: not indexed", file=sys.stderr)
    return 1 if failed else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m chematic.upgrade", description=__doc__.split("\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    check = commands.add_parser("check", help="compare stored values with current ones")
    check.add_argument("input")
    check.add_argument("--smiles-column", default="smiles")
    for name in CHECKS:
        check.add_argument(f"--{name}-column")
    check.add_argument("--tolerance", type=float, default=1e-3,
                       help="largest numeric difference counted as equal (default 0.001)")
    check.add_argument("--output", help="report file (default: standard output)")
    rebuild = commands.add_parser("rebuild-index", help="rebuild a fingerprint index snapshot")
    rebuild.add_argument("input")
    rebuild.add_argument("--smiles-column", default="smiles")
    rebuild.add_argument("--fingerprint", default="ecfp4")
    rebuild.add_argument("--output", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "check":
            return _check(args, check)
        return _rebuild(args)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())
