#!/usr/bin/env python3
"""Re-derive the readings in cases.tsv and check results.tsv.

Uses the standard library only. A tetrahedral mark says how the ligands after
the first one turn, so two spellings of one centre with the same mark describe
the same arrangement when an even permutation takes one ligand order to the
other.
"""

import csv
import sys
from pathlib import Path

RESULTS = {
    "smiles": {"form_1", "form_2", "unspecified", "inconsistent", "error"},
    "smarts": {"form_1", "form_2", "both", "neither", "inconsistent", "error"},
    "pair": {"match", "no match", "error"},
}


def _is_even(order, target):
    order = list(order)
    swaps = 0
    for i, ligand in enumerate(target):
        j = order.index(ligand, i)
        if i != j:
            order[i], order[j] = order[j], order[i]
            swaps += 1
    return swaps % 2 == 0


def _order(ligands, reading):
    """The four ligands in reading order; `^` is where the centre is written."""
    before, after = (part.split() for part in ligands.split("^"))
    if len(before) + len(after) == 4:
        return before + after
    return before + ["?"] + after if reading == "at_centre" else before + after + ["?"]


def predict(case):
    """The reference that each reading of the omitted ligand gives."""
    # Every reference has one ligand in front of its centre, where the two
    # readings agree.
    target = _order(case["reference_ligands"], "at_centre")
    return {
        reading: "form_1" if _is_even(_order(case["ligands"], reading), target) else "form_2"
        for reading in ("at_centre", "last")
    }


def read_table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def problems(cases, pairs, rows):
    """Everything wrong with the tables, as a list of messages."""
    found = []
    kinds = {case["id"]: case["kind"] for case in cases} | {pair["id"]: "pair" for pair in pairs}
    if len(kinds) != len(cases) + len(pairs):
        found.append("duplicate case id")
    for case in cases:
        if any(case[reading] != form for reading, form in predict(case).items()):
            found.append(f"{case['id']}: readings do not follow from the ligands")
        if case["form_2"] != case["form_1"].replace("@", "@@") or "@@" in case["form_1"]:
            found.append(f"{case['id']}: form_2 is not form_1 with @@")
    if [row["id"] for row in rows] != list(kinds):
        found.append("results.tsv does not list every case once, in order")
    for row in rows:
        for tool, result in row.items():
            if tool != "id" and result not in RESULTS[kinds.get(row["id"], "pair")]:
                found.append(f"{row['id']}: {tool} has {result!r}")
    return found


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    messages = problems(*(read_table(here / f"{name}.tsv") for name in ("cases", "pairs", "results")))
    print("\n".join(messages) or "ok")
    sys.exit(bool(messages))
