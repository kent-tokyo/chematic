#!/usr/bin/env python3
"""Find stored values that chematic 1.4.0 and later compute differently.

    python examples/upgrade_to_1_4.py data.csv --smiles-column smiles \
        --sa-column sa_score --canonical-column canonical_smiles \
        --output report.csv

Reads a CSV file of stored results and writes one report row per input row with
the new values. The input file is not changed.

``--sa-column`` holds ``Mol.sa_score`` values written by 1.3.
``--canonical-column`` holds ``Mol.smiles`` values written by 1.3 or earlier.

Morgan fingerprints from ``chematic.rdkit_compat`` written by 1.3 are not
checked: they all come from another algorithm, so recompute every one of them.
``Mol.ecfp4()`` bits are unchanged.

Exit status: 0 if nothing differs, 1 if some row differs or cannot be read.
"""

from __future__ import annotations

import argparse
import csv
import sys

import chematic

_REPORT = [
    "row", "smiles", "status",
    "sa_stored", "sa_score", "sa_changed", "sa_stored_is_approximate",
    "canonical_stored", "canonical_smiles", "canonical_changed",
]


def check_row(smiles: str, sa: str | None, canonical: str | None, tolerance: float) -> dict:
    """Report one stored row. ``None`` means the column was not requested."""
    out: dict = {"smiles": smiles, "status": "ok"}
    try:
        mol = chematic.from_smiles(smiles)
    except Exception as error:  # any reader error makes the row unverifiable
        out["status"] = f"unreadable SMILES: {error}"
        return out
    if sa is not None:
        out["sa_stored"] = sa
        out["sa_score"] = mol.sa_score
        try:
            stored = float(sa)
        except ValueError:
            out["status"] = "unreadable SA score"
        else:
            out["sa_changed"] = not abs(stored - mol.sa_score) <= tolerance
            out["sa_stored_is_approximate"] = (
                abs(stored - mol.approximate_sa_score) <= tolerance
            )
    if canonical is not None:
        out["canonical_stored"] = canonical
        out["canonical_smiles"] = mol.smiles
        out["canonical_changed"] = canonical != mol.smiles
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("input")
    parser.add_argument("--smiles-column", default="smiles")
    parser.add_argument("--sa-column")
    parser.add_argument("--canonical-column")
    parser.add_argument("--tolerance", type=float, default=1e-3,
                        help="largest SA score difference counted as equal (default 0.001)")
    parser.add_argument("--output", help="report file (default: standard output)")
    args = parser.parse_args(argv)
    if not (args.sa_column or args.canonical_column):
        parser.error("give --sa-column, --canonical-column or both")

    with open(args.input, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        wanted = [c for c in (args.smiles_column, args.sa_column, args.canonical_column) if c]
        missing = [c for c in wanted if c not in (reader.fieldnames or [])]
        if missing:
            parser.error(f"no column named {', '.join(missing)} in {args.input}")
        rows = list(reader)

    report = []
    for number, row in enumerate(rows, start=2):  # line 1 is the header
        result = check_row(
            row[args.smiles_column],
            row[args.sa_column] if args.sa_column else None,
            row[args.canonical_column] if args.canonical_column else None,
            args.tolerance,
        )
        result["row"] = number
        report.append(result)

    out = open(args.output, "w", newline="", encoding="utf-8") if args.output else sys.stdout
    try:
        writer = csv.DictWriter(out, fieldnames=_REPORT)
        writer.writeheader()
        writer.writerows(report)
    finally:
        if args.output:
            out.close()

    sa = sum(bool(r.get("sa_changed")) for r in report)
    smiles = sum(bool(r.get("canonical_changed")) for r in report)
    unread = sum(r["status"] != "ok" for r in report)
    print(
        f"{len(report)} rows: {sa} SA scores differ, {smiles} canonical SMILES differ, "
        f"{unread} could not be checked",
        file=sys.stderr,
    )
    return 1 if sa or smiles or unread else 0


if __name__ == "__main__":
    raise SystemExit(main())
