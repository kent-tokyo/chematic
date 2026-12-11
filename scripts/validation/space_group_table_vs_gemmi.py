#!/usr/bin/env python3
"""Check chematic's space-group table against gemmi and spglib.

For every setting in ``gemmi.spacegroup_table()`` (530 International Tables
settings plus gemmi's non-standard extras) this compares the operation set
chematic generates from the Hall symbol with gemmi's. For the 530 standard
settings it also compares with spglib's database (``hall_number`` 1-530).
Operations are compared as sets, translations modulo 1 in 1/24 units.

    pip install gemmi spglib
    python scripts/validation/space_group_table_vs_gemmi.py
    python scripts/validation/space_group_table_vs_gemmi.py --emit-rust-hashes

``--emit-rust-hashes`` prints the ``GEMMI_HASHES`` rows of
``crates/chematic-mol/src/space_group/tests.rs``.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction

import gemmi
import spglib

import chematic


def parse_xyz(triplet: str) -> tuple[int, ...]:
    rows = []
    trans = []
    for expr in triplet.split(","):
        coef = {"x": 0, "y": 0, "z": 0}
        const = Fraction(0)
        expr = expr.replace("-", "+-")
        for term in filter(None, expr.split("+")):
            sign = -1 if term.startswith("-") else 1
            term = term.lstrip("-")
            if term in coef:
                coef[term] += sign
            else:
                const += sign * Fraction(term)
        rows += [coef["x"], coef["y"], coef["z"]]
        trans.append(int(const % 1 * 24))
    return tuple(rows + trans)


def gemmi_ops(sg) -> list[tuple[int, ...]]:
    out = []
    for op in sg.operations():
        rot = [v // 24 for row in op.rot for v in row]
        out.append(tuple(rot + [v % 24 for v in op.tran]))
    return sorted(out)


def spglib_ops(hall_number: int) -> list[tuple[int, ...]]:
    sym = spglib.get_symmetry_from_database(hall_number)
    out = []
    for r, t in zip(sym["rotations"], sym["translations"]):
        tr = [round((Fraction(float(v)).limit_denominator(24) % 1) * 24) for v in t]
        out.append(tuple([int(v) for v in r.flatten()] + tr))
    return sorted(out)


def fnv(ops) -> int:
    h = 0xCBF29CE484222325
    for op in ops:
        for v in op:
            h ^= v & 0xFF
            h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return h


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--emit-rust-hashes", action="store_true")
    args = ap.parse_args()
    table = list(gemmi.spacegroup_table())
    if args.emit_rust_hashes:
        for sg in table:
            ops = gemmi_ops(sg)
            print(f'    (r#"{sg.hall}"#, {len(ops)}, 0x{fnv(ops):016x}),')
        return 0
    gemmi_mismatch, spglib_mismatch, name_mismatch = [], [], []
    for index, sg in enumerate(table):
        ours = chematic.space_group(hall=sg.hall)
        mine = sorted(parse_xyz(t) for t in ours["operations"])
        if mine != gemmi_ops(sg):
            gemmi_mismatch.append(sg.xhm())
        if index < 530 and mine != spglib_ops(index + 1):
            spglib_mismatch.append(sg.xhm())
        if index < 530:
            # The name lookup lands on a setting with the same operations.
            by_name = chematic.space_group(sg.xhm())
            if by_name["hall"] != sg.hall:
                name_mismatch.append(sg.xhm())
    result = {
        "gemmi": gemmi.__version__,
        "spglib": spglib.__version__,
        "settings": len(table),
        "standard_settings_vs_spglib": 530,
        "gemmi_mismatches": gemmi_mismatch,
        "spglib_mismatches": spglib_mismatch,
        "name_lookup_mismatches": name_mismatch,
    }
    print(json.dumps(result, indent=2))
    return 1 if gemmi_mismatch or spglib_mismatch or name_mismatch else 0


if __name__ == "__main__":
    sys.exit(main())
