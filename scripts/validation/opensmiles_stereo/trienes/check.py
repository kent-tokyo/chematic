"""Recompute the text interpretation, validate coverage, and compare runs."""

import sys
from collections import defaultdict
from pathlib import Path

from corpus import CASES, NAMES, ROOT, align, inputs, load, save, state_text


def keyed(rows, keys):
    data = {tuple(row[k] for k in keys): row for row in rows}
    assert len(rows) == len(data)
    return data


def main(dest):
    def derived(name, rows):
        path = dest / name
        if dest.resolve() == (ROOT / "baseline").resolve():
            assert load(path) == [
                {k: str(v) for k, v in row.items()} for row in rows
            ], name
        else:
            save(path, rows)

    assert load(ROOT / "cases.tsv") == inputs()
    wr = keyed(load(dest / "writers.tsv"), ["id", "writer"])
    tr = keyed(load(dest / "transfers.tsv"), ["id", "writer", "reader"])
    assert len(wr) == 1060 and len(tr) == 5300
    summary = []
    matrix = []
    identical = defaultdict(list)
    for key, group, expected, placement, s, paths in CASES:
        row = {"id": key, "input": s, "expected": expected}
        for w in NAMES:
            rec = wr[key, w]
            assert expected == rec["expected"]
            out = rec["output"]
            observed = state_text(out, align(s, out, paths))
            assert observed == rec["encoded"]
            identical[w, out].append((key, expected))
            row[w] = observed
            for r in NAMES:
                t = tr[key, w, r]
                for k in ("expected", "initial", "encoded"):
                    assert t[k] == rec[k]
                assert t["version"] == wr[key, r]["version"]
        matrix.append(row)
    derived("matrix.tsv", matrix)
    collisions = [
        {
            "writer": w,
            "output": out,
            "input_ids": " ".join(k for k, _ in obs),
            "states": " ".join(sorted({v for _, v in obs})),
        }
        for (w, out), obs in identical.items()
        if len({v for _, v in obs}) > 1
    ]
    if collisions:
        derived("collisions.tsv", collisions)
    for w in NAMES:
        data = [x for x in wr.values() if x["writer"] == w]
        target = [
            x for x in data if x["expected"][1] == "U" and x["expected"].count("U") == 1
        ]
        outer = [
            x for x in data if x["expected"][1] != "U" and "U" in x["expected"][::2]
        ]
        control = [x for x in data if x not in target and x not in outer]
        assert (len(target), len(control), len(outer)) == (104, 98, 10)
        row = {
            "writer": w,
            "version": data[0]["version"],
            "initial_match_212": sum(x["expected"] == x["initial"] for x in data),
            "preserved_104": sum(x["expected"] == x["encoded"] for x in target),
            "middle_E": sum(x["encoded"][1] == "E" for x in target),
            "middle_Z": sum(x["encoded"][1] == "Z" for x in target),
            "outer_lost": sum("U" in x["encoded"][::2] for x in target),
            "control_match_98": sum(x["expected"] == x["encoded"] for x in control),
            "outer_unspecified_preserved_10": sum(
                x["expected"] == x["encoded"] for x in outer
            ),
            "outer_added": sum(
                a == "U" and b != "U"
                for x in outer
                for a, b in zip(x["expected"][::2], x["encoded"][::2])
            ),
            "reread_matches_text_1060": sum(
                t["reread"] == t["encoded"] for t in tr.values() if t["writer"] == w
            ),
            "same_text_different_states": sum(x["writer"] == w for x in collisions),
        }
        summary.append(row)
        print(
            w,
            row["preserved_104"],
            "/104 preserved,",
            row["control_match_98"],
            "/98 controls,",
            row["outer_unspecified_preserved_10"],
            "/10 with an unspecified outer bond",
        )
    derived("summary.tsv", summary)
    pairs = []
    for w in NAMES:
        pair = {"writer": w}
        for r in NAMES:
            pair[r] = sum(
                v["expected"] == v["reread"]
                for v in tr.values()
                if v["writer"] == w and v["reader"] == r
            )
        pairs.append(pair)
    derived("pairs.tsv", pairs)
    if dest.resolve() != (ROOT / "baseline").resolve():
        diffs = 0
        for table, keys, fields in [
            ("writers", ["id", "writer"], ["initial", "encoded"]),
            ("transfers", ["id", "writer", "reader"], ["reread"]),
        ]:
            ref = keyed(load(ROOT / "baseline" / (table + ".tsv")), keys)
            now = wr if table == "writers" else tr
            for key in ref:
                for col in fields:
                    if ref[key][col] != now[key][col]:
                        diffs += 1
                        print(key, col, ref[key][col], "->", now[key][col])
        print(diffs, "state changes from baseline")
        if diffs:
            raise SystemExit(1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "baseline")
