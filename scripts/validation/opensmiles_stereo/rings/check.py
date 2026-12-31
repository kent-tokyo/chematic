"""Verify the suite and summarize a run. Python standard library only."""

import csv
import re
import sys
from collections import Counter
from pathlib import Path

from build_cases import rows
from reader import ENGINES, ROOT, expected_graph


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def orientation(s, path):
    """Independently project each written direction onto a four-atom path."""
    prev = -1
    last = -1
    stack = []
    pending = {}
    arrows = []
    mark = None
    for x in re.findall(r"Cl|[CNOF]|%\d\d|\d|[().=/\\-]", s):
        if x in ("/", "\\"):
            mark = 1 if x == "/" else -1
        elif x == "(":
            stack.append(prev)
        elif x == ")":
            prev = stack.pop()
        elif x == ".":
            prev = -1
        elif x == "=":
            continue
        elif x.isalpha():
            last += 1
            if mark:
                arrows.append((prev, last, mark))
            prev = last
            mark = None
        else:
            label = int(x.lstrip("%"))
            if label in pending:
                first, opening = pending.pop(label)
                if opening:
                    arrows.append((first, prev, opening))
                if mark:
                    arrows.append((prev, first, mark))
            else:
                pending[label] = (prev, mark)
            mark = None
    assert not pending and not stack
    a, b, c, d = path
    symbols, edges = expected_graph(s)
    assert (min(b, c), max(b, c), 2) in edges
    assert symbols[b] == symbols[c] == "C"
    signs = []
    for i, j in [(a, b), (c, d)]:
        assert (min(i, j), max(i, j), 1) in edges
        seen = {m if x == i else -m for x, y, m in arrows if {x, y} == {i, j}}
        if len(seen) > 1:
            return "conflict"
        signs.append(next(iter(seen), None))
    if signs == [None, None]:
        return "U"
    assert None not in signs
    return "E" if signs[0] == signs[1] else "Z"


def check_cases():
    assert read(ROOT / "cases.tsv") == rows
    assert len({r["id"] for r in rows}) == len({r["input"] for r in rows}) == 96
    assert Counter(r["expected"] for r in rows) == {
        "E": 26,
        "Z": 26,
        "U": 2,
        "conflict": 16,
        "invalid": 10,
        "graph": 16,
    }
    for row in rows:
        if row["path"]:
            path = list(map(int, row["path"].split(",")))
            assert orientation(row["input"], path) == row["expected"], row["id"]
        if row["expected"] == "graph":
            assert expected_graph(row["input"])
    for group, seq in [("issue14", "EZZEXEZX"), ("pr15", "ZZZEEEXX")]:
        assert (
            "".join(
                "X" if x["expected"] == "conflict" else x["expected"]
                for x in rows
                if x["group"] == group
            )
            == seq
        )


def main(folder):
    check_cases()
    records = read(folder / "results.tsv")
    obs = {(r["id"], r["engine"]): r["observed"] for r in records}
    assert len(records) == len(obs) == len(rows) * len(ENGINES)
    valid = {"E", "Z", "U", "graph", "reject", "accepted", "unresolved", "graph_diff"}
    assert set(obs.values()) <= valid
    matrix = []
    for row in rows:
        r = {k: row[k] for k in ("id", "input", "basis", "expected")}
        r.update({e: obs[row["id"], e] for e in ENGINES})
        matrix.append(r)
    print(
        "engine         rule_ok/54  proposed_ok/16  invalid_rejected/10  conflict_outcomes"
    )
    for e in ENGINES:

        def agree(basis, e=e):
            return sum(
                r[e] == r["expected"]
                for r in matrix
                if r["basis"] == basis and r["expected"] not in ("invalid", "conflict")
            )

        count = sum(r[e] == "reject" for r in matrix if r["expected"] == "invalid")
        conflicts = Counter(r[e] for r in matrix if r["expected"] == "conflict")
        print(
            f"{e:14} {agree('rule'):10} {agree('proposal'):15} {count:20}  {dict(conflicts)}"
        )
    if folder.resolve() == (ROOT / "baseline").resolve():
        assert matrix == read(folder / "matrix.tsv"), (
            "baseline matrix differs from results"
        )
    else:
        with (folder / "matrix.tsv").open("w", encoding="utf8", newline="") as f:
            w = csv.DictWriter(f, list(matrix[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(matrix)
        base = {
            (r["id"], r["engine"]): r["observed"]
            for r in read(ROOT / "baseline/results.tsv")
        }
        delta = [(k, base[k], obs[k]) for k in obs if base[k] != obs[k]]
        for k, x, y in delta:
            print(*k, x, "->", y)
        print(f"{len(delta)} differences against baseline")
        if delta:
            sys.exit(1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "baseline")
