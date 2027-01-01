"""Build the fixed Phase 2 corpus. No chemistry package required."""

import argparse
import csv
from pathlib import Path

FIELDS = [
    "id",
    "group",
    "input",
    "basis",
    "expected",
    "path",
    "reference_E",
    "reference_Z",
    "reference_U",
]
rows = []
D = "\\"
# Each pair gives the marks at first and second occurrence, in that order.
pairs = [("/", ""), (D, ""), ("", "/"), ("", D), ("/", "/"), ("/", D), (D, "/"), (D, D)]


def add(group, i, smi, basis, expected, path="", ref=""):
    refs = [ref.replace("~", mark) for mark in ("/", D, "")]
    rows.append(
        dict(zip(FIELDS, [f"{group}-{i:02}", group, smi, basis, expected, path, *refs]))
    )


def series(group, template, path, ref, flip=False, order=range(8)):
    # Forward along the selected ligand-C=C-ligand path vs first occurrence.
    for i, j in enumerate(order, 1):
        a, b = pairs[j]
        normalized = a or ("/" if b == D else D)
        if a == b:
            status, expected = "proposal", "conflict"
        else:
            status = "proposal" if a and b else "rule"
            expected = "E" if (normalized == "/") != flip else "Z"
        add(group, i, template.format(a, b), status, expected, path, ref)


series("issue14", "C1CCCO/C1=C{}2CCCCN{}2", "4,5,6,11", "C1CCCO/C1=C2~NCCCC2")
series(
    "pr15",
    "C{}1CCCCCCCCC/C=C{}1",
    "9,10,11,0",
    "C1CCCCCCCC/C=C~C1",
    True,
    [5, 0, 3, 6, 1, 2, 7, 4],
)
series("exoN", "F/C=C{}1CCCCN{}1", "0,1,2,7", "F/C=C1~NCCCC1")
series("exoO", "O{}1CCCCC{}1=C/C", "0,5,6,7", "C1CCCC(=C~C)/O1", False)
series("splitR", "C/C=C{}1.C{}1", "0,1,2,3", "C/C=C~C")
series("splitL", "F{}1.C{}1=C/Cl", "0,1,2,3", "F/C=C~Cl")
series("numeric", "F/C=C{}1CCCCN{}%01", "0,1,2,7", "F/C=C1~NCCCC1")

for n, (a, b, c, d) in enumerate(
    [
        ("/", "", "/", ""),
        ("/", "", D, ""),
        ("", D, "", D),
        ("", D, "", "/"),
        ("/", D, "/", D),
        ("/", D, D, "/"),
        ("/", "/", "/", D),
        ("/", D, D, D),
    ],
    1,
):
    expected = (
        "conflict"
        if a == b or c == d
        else ("E" if (a == "/" or b == D) == (c == "/" or d == D) else "Z")
    )
    add(
        "both",
        n,
        f"F{a}1.C{b}1=C{c}2.Cl{d}2",
        "proposal" if a and b else "rule",
        expected,
        "0,1,2,3",
        "F/C=C~Cl",
    )
for i, (s, e, p, r) in enumerate(
    [
        ("F/C=C/Cl", "E", "0,1,2,3", "F/C=C~Cl"),
        (r"F/C=C\Cl", "Z", "0,1,2,3", "F/C=C~Cl"),
        (r"C(\F)=C/Cl", "E", "1,0,2,3", "F/C=C~Cl"),
        ("C(/F)=C/Cl", "Z", "1,0,2,3", "F/C=C~Cl"),
        ("FC=C1CCCCN1", "U", "0,1,2,7", "F/C=C1~NCCCC1"),
        ("FC=CCl", "U", "0,1,2,3", "F/C=C~Cl"),
        (r"C/C(\F)=C/F", "invalid", "", ""),
        (r"C/C(\F)=C/C", "invalid", "", ""),
    ],
    1,
):
    add("control", i, s, "rule", e, p, r)
good = [
    "C1CCCCC1",
    "C0CCCCC0",
    "C%25CCCCC%25",
    "C1CCCCC%01",
    "C%00CCCCC%00",
    "C=1CCCCC=1",
    "C=1CCCCC1",
    "C1CCCCC=1",
    "C1CCCCC1C1CCCCC1",
    "C12(CCCCC1)CCCCC2",
    "C1.C1",
    "C1.C12.C2",
    "C%123(CCCCC%12)CCCCC3",
    "C%01CCCCC1",
    "C-1CCCCC-1",
    "C1=CCCCC1",
]
bad = [
    "C-1CCCCC=1",
    "C=1CCCCC-1",
    "C1CCC",
    "C12CCCCC12",
    "C12C2CCC1",
    "C11",
    "C.1CCCCC.1",
    "C1CCCCC2",
]
for i, s in enumerate(good + bad, 1):
    add("ring", i, s, "rule", "graph" if s in good else "invalid")
for r in rows:
    if r["reference_U"]:
        r["reference_U"] = r["reference_U"].replace("/", "")
    # In this traversal the O bond is written from carbon towards O.
    if r["group"] == "exoO":
        r["reference_E"], r["reference_Z"] = r["reference_Z"], r["reference_E"]
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    with args.output.open("x", newline="", encoding="utf8") as f:
        w = csv.DictWriter(
            f,
            [k for k in FIELDS if k != "expected"] + ["expected"],
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)
