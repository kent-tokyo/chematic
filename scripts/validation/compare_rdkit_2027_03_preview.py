#!/usr/bin/env python3
"""Compare chematic's RDKit 2027.03 preview with the RDKit development oracle.

Usage: compare_rdkit_2027_03_preview.py PACKET_DIR SUMMARY.json

PACKET_DIR holds the oracle packet (``*.next.jsonl``, from
``rdkit-2027-03-preview-oracle.yml``) and chematic's output next to it
(``*.chem.jsonl``, from the ``rdkit_next_preview_dump`` example).

Lanes:
* SMILES lanes (upstream cases, sulfonium, corpus): canonical SMILES equal.
* wiggly: the written V2000 wiggly bonds (atom pair and narrow end) equal,
  and no wedge on a wiggly bond. Wedge placement itself is a layout choice
  and is reported, not gated.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path


def load(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def bond_rows(block: str) -> list[tuple[int, int, int, int]]:
    lines = block.split("\n")
    atoms, bonds = int(lines[3][0:3]), int(lines[3][3:6])
    rows = []
    for line in lines[4 + atoms : 4 + atoms + bonds]:
        rows.append(tuple(int(line[i : i + 3]) for i in (0, 3, 6, 9)))
    return rows


def smiles_lane(next_rows: list[dict], chem_rows: list[dict]) -> dict:
    assert len(next_rows) == len(chem_rows)
    mismatches = []
    for n, c in zip(next_rows, chem_rows):
        if "smiles" not in n:
            continue
        if n.get("smiles") != c.get("smiles"):
            mismatches.append({"input": n["input"], "rdkit": n["smiles"], "chematic": c.get("smiles")})
    compared = sum(1 for n in next_rows if "smiles" in n)
    unstable = sum(1 for n in next_rows if "smiles" in n and n.get("reparsed") != n["smiles"])
    return {
        "compared": compared,
        "mismatches": len(mismatches),
        "rdkit_round_trip_unstable": unstable,
        "examples": mismatches[:20],
    }


def wiggly_lane(next_rows: list[dict], chem_rows: list[dict]) -> dict:
    assert len(next_rows) == len(chem_rows)
    wiggly_mismatch, wedge_on_wiggly, wedge_same, compared = [], 0, 0, 0
    for n, c in zip(next_rows, chem_rows):
        if "v2000" not in n or "v2000" not in c:
            continue
        compared += 1
        rn, rc = bond_rows(n["v2000"]), bond_rows(c["v2000"])
        wn = {(a, b) for a, b, _, s in rn if s == 4}
        wc = {(a, b) for a, b, _, s in rc if s == 4}
        if wn != wc:
            wiggly_mismatch.append({"row": n["row"], "rdkit": sorted(wn), "chematic": sorted(wc)})
        pairs = {frozenset(p) for p in wc}
        if any(s in (1, 6) and frozenset((a, b)) in pairs for a, b, _, s in rc):
            wedge_on_wiggly += 1
        en = {(a, b, s) for a, b, _, s in rn if s in (1, 6)}
        ec = {(a, b, s) for a, b, _, s in rc if s in (1, 6)}
        wedge_same += en == ec
    return {
        "compared": compared,
        "wiggly_mismatches": len(wiggly_mismatch),
        "chematic_wedge_on_wiggly": wedge_on_wiggly,
        "identical_wedge_sets_informational": wedge_same,
        "examples": wiggly_mismatch[:20],
    }


def main() -> None:
    packet, summary_path = Path(sys.argv[1]), Path(sys.argv[2])
    commit = (packet / "rdkit_commit.txt").read_text().strip()
    summary: dict = {"rdkit_commit": commit, "lanes": {}}
    lanes = [("upstream_cases", packet / "upstream_cases", "smiles")]
    for split in ("dev", "unseen"):
        for name, kind in (("sulfonium", "smiles"), ("corpus", "smiles"), ("wiggly", "sdf")):
            lanes.append((f"{split}/{name}", packet / split / name, kind))
    for label, stem, kind in lanes:
        n = load(stem.with_suffix(".next.jsonl"))
        c = load(stem.with_suffix(".chem.jsonl"))
        summary["lanes"][label] = smiles_lane(n, c) if kind == "smiles" else wiggly_lane(n, c)
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    for label, lane in summary["lanes"].items():
        print(label, {k: v for k, v in lane.items() if k != "examples"})
    failed = [
        label
        for label, lane in summary["lanes"].items()
        if lane.get("mismatches") or lane.get("wiggly_mismatches") or lane.get("chematic_wedge_on_wiggly")
    ]
    if failed:
        sys.exit(f"mismatching lanes: {failed}")


if __name__ == "__main__":
    main()
