#!/usr/bin/env python3
"""Run the Open Babel issue reproducer set through chematic and Open Babel.

Each case in validation/openbabel_issue_repros/cases.jsonl is a structure
from an Open Babel issue and a conversion path (one or more formats). Both
tools take the input through the path and back to SMILES. The referee is
RDKit: the RDKit canonical SMILES of the result must equal that of the
input (or of `expected_smiles`). Reactions compare each side's sorted
component SMILES with atom maps.

Outcomes per tool and case:
  preserved - the structure came back unchanged
  changed   - a structure came back, but a different one (silent change)
  error     - the tool refused or failed (an explicit failure, not silent)

chematic runs every hop as `convert --checked --policy report_only`: the
output is written whatever the check finds, and a hop the default strict
policy would reject marks the case `flagged`, so a `changed` result that
chematic flagged is not silent.

Usage:
  openbabel_issue_repros.py --chematic target/release/chematic \
      --obabel "$(command -v obabel)" --output results.json

Import order matters in one process: RDKit is imported before anything
that loads Open Babel. Open Babel runs only as a subprocess here.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "validation" / "openbabel_issue_repros" / "cases.jsonl"

# chematic format IDs for the case vocabulary; Open Babel uses the same
# IDs except for SMILES input.
CHEMATIC_FORMAT = {"smi": "smiles", "rsmi": "rsmi"}
OB_FORMAT = {"rsmi": "smi"}
DRAWINGS = {"cdxml", "cdx", "mrv"}
SUFFIX = {"rsmi": "smi", "can": "smi"}
# Statuses the default strict policy rejects.
STRICT_REJECTS = {"unverified", "lost", "changed"}


def canonical(smiles: str, reaction: bool) -> str | None:
    smiles = smiles.strip().split()[0] if smiles.strip() else ""
    if not smiles:
        return None
    if reaction:
        parts = smiles.split(">")
        if len(parts) != 3:
            return None
        sides = []
        for part in parts:
            comps = []
            for comp in filter(None, part.split(".")):
                mol = Chem.MolFromSmiles(comp)
                if mol is None:
                    return None
                comps.append(Chem.MolToSmiles(mol))
            sides.append(".".join(sorted(comps)))
        return ">".join(sides)
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else Chem.MolToSmiles(mol)


def truth(case: dict) -> str | None:
    reaction = case["input_format"] == "rsmi"
    if case.get("expected_smiles"):
        return canonical(case["expected_smiles"], reaction)
    return canonical(case["input"], reaction)


def run(cmd: list[str], timeout: int = 60) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)


def chematic_path(exe: str, case: dict, work: Path) -> dict:
    fmt = case["input_format"]
    src = work / f"c0.{SUFFIX.get(fmt, fmt)}"
    src.write_text(case["input"])
    hops = case["path"] + (["rsmi"] if fmt == "rsmi" else ["smi"])
    flagged = []
    current, cur_fmt = src, fmt
    for k, hop in enumerate(hops):
        out = work / f"c{k + 1}.{SUFFIX.get(hop, hop)}"
        base = [
            exe,
            "convert",
            "--input-format",
            CHEMATIC_FORMAT.get(cur_fmt, cur_fmt),
            "--output-format",
            CHEMATIC_FORMAT.get(hop, hop),
            "-i",
            str(current),
        ]
        report = work / f"c{k + 1}.jsonl"
        # The record check compares molecules: reactions convert unchecked.
        checked = [] if fmt == "rsmi" else ["--checked", "--policy", "report_only", "--report", str(report)]
        proc = run(base + checked + ["-o", str(out)])
        if proc.returncode != 0 or not out.exists() or out.stat().st_size == 0:
            return {"outcome": "error", "flagged": flagged, "detail": proc.stderr.strip()[:300]}
        for line in report.read_text().splitlines() if checked else []:
            record = json.loads(line)
            if "schema" not in record and record.get("worst") in STRICT_REJECTS:
                flagged.append(hop)
        current, cur_fmt = out, hop
    return {"smiles": current.read_text().strip(), "flagged": flagged}


def obabel_path(exe: str, case: dict, work: Path) -> dict:
    fmt = case["input_format"]
    src = work / f"o0.{SUFFIX.get(fmt, fmt)}"
    src.write_text(case["input"])
    hops = case["path"] + ["smi"]
    current, cur_fmt = src, fmt
    for k, hop in enumerate(hops):
        out = work / f"o{k + 1}.{SUFFIX.get(hop, hop)}"
        cmd = [exe, f"-i{OB_FORMAT.get(cur_fmt, cur_fmt)}", str(current), f"-o{OB_FORMAT.get(hop, hop)}", "-O", str(out)]
        if hop in DRAWINGS and cur_fmt in ("smi", "can", "rsmi"):
            cmd.append("--gen2D")
        try:
            proc = run(cmd)
        except subprocess.TimeoutExpired:
            return {"outcome": "error", "detail": "timeout"}
        if proc.returncode != 0 or not out.exists() or out.stat().st_size == 0:
            return {"outcome": "error", "detail": proc.stderr.strip()[:300]}
        current, cur_fmt = out, hop
    return {"smiles": current.read_text().strip().split("\t")[0]}


def grade(result: dict, want: str | None, reaction: bool) -> dict:
    if result.get("outcome") == "error":
        return result
    got = canonical(result["smiles"], reaction)
    result["canonical"] = got
    result["outcome"] = "preserved" if got is not None and got == want else "changed"
    return result


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--chematic", required=True)
    ap.add_argument("--obabel", default="obabel")
    ap.add_argument("--cases", default=str(CASES))
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    cases = [json.loads(line) for line in Path(args.cases).read_text().splitlines() if line.strip()]
    rows = []
    for case in cases:
        reaction = case["input_format"] == "rsmi"
        want = truth(case)
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            chem = grade(chematic_path(args.chematic, case, work), want, reaction)
            ob = grade(obabel_path(args.obabel, case, work), want, reaction)
        chem["silent"] = chem["outcome"] == "changed" and not chem["flagged"]
        rows.append({"id": case["id"], "issue": case["issue"], "path": case["path"], "truth": want, "chematic": chem, "openbabel": ob})
        print(f"{case['id']:38} chematic={chem['outcome']:9}{'(flagged)' if chem['flagged'] else '':10} openbabel={ob['outcome']}")
    summary = {}
    for tool in ("chematic", "openbabel"):
        counts = {"preserved": 0, "changed": 0, "error": 0}
        for row in rows:
            counts[row[tool]["outcome"]] += 1
        summary[tool] = counts
    summary["chematic"]["silent_changes"] = sum(r["chematic"]["silent"] for r in rows)
    summary["cases"] = len(rows)
    summary["issues"] = len({r["issue"] for r in rows})
    Path(args.output).write_text(json.dumps({"summary": summary, "rows": rows}, indent=1) + "\n")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
