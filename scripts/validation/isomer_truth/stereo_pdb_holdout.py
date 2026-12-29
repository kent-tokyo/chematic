#!/usr/bin/env python3
"""Stereo conversion on unseen PDB ligands, graded by the toolkit-free referee.

``run`` grades every conversion path of the installed chematic on each record of
a 3D SDF; the truth is the referee's own reading of the record's coordinates.
``judge`` applies the criteria of PROTOCOL.md to a baseline and a candidate run.
"""

import argparse
import collections
import json
import sys

import adapters
import runner
from referee import molfile as RM
from referee.identity import cleanup
from referee.model import fold_hydrogens


def records(path):
    for block in open(path).read().split("$$$$\n"):
        if block.strip():
            yield block.split("\n", 1)[0].strip(), block.split("M  END")[0] + "M  END\n"


def run(args):
    adapter = adapters.ChematicAdapter()
    excluded = collections.Counter()
    with open(args.out, "w") as out:
        for name, block in records(args.sdf):
            try:
                full = RM.parse(block)
                truth = cleanup(fold_hydrogens(full.copy()))
                truth.full = full
                truth.drawing2d = None
                inputs, _ = runner.make_inputs(name, truth, truth.coords)
            except Exception as exc:  # noqa: BLE001
                excluded[type(exc).__name__] += 1
                continue
            for order, per_order in inputs.items():
                for src, dst in runner.PATHS:
                    if not adapter.supports("mol" if src == "mol3d" else src, dst):
                        continue
                    try:
                        result = runner.grade_path(adapter, truth, per_order, src, dst)
                    except Exception as exc:  # noqa: BLE001
                        result = {"outcome": "grader_error", "error": str(exc)[:200]}
                    result.pop("output", None)
                    out.write(json.dumps({"id": name, "order": order, "path": f"{src}->{dst}", **result}) + "\n")
    print("excluded records:", dict(excluded))


def load(path):
    rows = (json.loads(line) for line in open(path))
    return {(r["id"], r["order"], r["path"]): r for r in rows if r["outcome"] != "excluded_input"}


def judge(args):
    base, cand = load(args.baseline), load(args.candidate)
    if set(base) != set(cand):
        sys.exit("the two runs cover different conditions")
    wrong = [k for k, r in cand.items() if r.get("stereo_flip") or r.get("false_assignment")]
    new_wrong = [k for k in wrong if not (base[k].get("stereo_flip") or base[k].get("false_assignment"))]
    worse = [k for k in cand if base[k]["outcome"] == "correct" and cand[k]["outcome"] != "correct"]
    better = [k for k in cand if base[k]["outcome"] != "correct" and cand[k]["outcome"] == "correct"]
    print(f"conditions: {len(cand)}, records: {len({k[0] for k in cand})}")
    for label, run_ in (("baseline", base), ("candidate", cand)):
        print(f"{label}: {dict(collections.Counter(r['outcome'] for r in run_.values()))}")
    print(f"better: {len(better)}, worse: {len(worse)}, flips or false assignments: {len(wrong)} "
          f"({len(new_wrong)} not in baseline)")
    for key in (wrong + worse)[:40]:
        print(" ", *key, base[key]["outcome"], "->", cand[key]["outcome"])
    for key in [k for k, r in cand.items() if r["outcome"] != "correct"][:40]:
        print(" not correct:", *key, cand[key]["outcome"])
    if wrong or worse:
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    one = sub.add_parser("run")
    one.add_argument("sdf")
    one.add_argument("--out", required=True)
    two = sub.add_parser("judge")
    two.add_argument("baseline")
    two.add_argument("candidate")
    args = parser.parse_args()
    {"run": run, "judge": judge}[args.cmd](args)


if __name__ == "__main__":
    main()
