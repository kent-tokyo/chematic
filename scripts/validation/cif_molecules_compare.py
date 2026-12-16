"""Compare chematic `cif_molecules` with CIF moiety formulas and Open Babel.

Input: the JSON lines printed by
`cargo run --release -p chematic-mol --features crystal --example cif_molecules_dump -- FILE...`.

For every CIF it reports
- `moiety`: whether the set of distinct heavy-atom formulas of chematic's
  molecules equals the set from the CIF's own `_chemical_formula_moiety`
  (the authors' statement of which molecules/ions the crystal contains);
- `rdkit`: whether RDKit can sanitize every chematic SMILES;
- `openbabel`: whether Open Babel's `obabel FILE -osmi` fragment set (after
  RDKit canonicalisation, hydrogens removed) equals chematic's.

Usage: python cif_molecules_compare.py DUMP.jsonl [--obabel PATH|python] [--out JSON]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

TOKEN = re.compile(r"([A-Z][a-z]?)(\d+(?:\.\d+)?)?")


def cif_value(text: str, tag: str) -> str | None:
    """The value of a single CIF data item (quoted, bare or ;-text block)."""
    lines = text.splitlines()
    for i, line in enumerate(lines):
        parts = line.strip().split(None, 1)
        if not parts or parts[0].lower() != tag:
            continue
        rest = parts[1].strip() if len(parts) > 1 else ""
        if not rest:
            nxt = lines[i + 1] if i + 1 < len(lines) else ""
            if nxt.startswith(";"):
                block = [nxt[1:]]
                for more in lines[i + 2 :]:
                    if more.startswith(";"):
                        break
                    block.append(more)
                return " ".join(block).strip()
            rest = nxt.strip()
        if rest[:1] and rest[0] in "'\"":
            q = rest[0]
            return rest[1:].split(q, 1)[0]
        return rest
    return None


def moiety_formulas(text: str) -> set[str] | None:
    """Distinct heavy-atom formulas named by `_chemical_formula_moiety`."""
    raw = cif_value(text, "_chemical_formula_moiety")
    if raw is None:
        return None
    raw = raw.strip()
    if raw in {"?", "."} or not raw:
        return None
    out = set()
    for part in re.split(r"[,*]", raw):
        part = re.sub(r"^\s*[\d.]+\s*(?=[(A-Z])", "", part.strip())
        part = part.strip().strip("()")
        part = re.sub(r"\d*[+-]$|\s\d*[+-]\b", "", part)
        counts: Counter[str] = Counter()
        for el, n in TOKEN.findall(part):
            if el in ("H", "D"):
                continue
            counts[el] += float(n) if n else 1
        if counts:
            out.add(formula(counts))
    return out or None


def formula(counts) -> str:
    keys = sorted(counts, key=lambda e: (e != "C", e))
    return "".join(f"{e}{counts[e]:g}" for e in keys)


def canonical(smiles: str) -> str | None:
    # Any RDKit failure (parse, sanitisation, or the re-sanitisation inside
    # RemoveHs) marks the molecule invalid rather than stopping the run.
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        return Chem.MolToSmiles(Chem.RemoveHs(mol))
    except Exception:
        return None


def invalid_reason(smiles: str) -> str:
    """First line of RDKit's complaint about a molecule `canonical` refused."""
    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None:
            return "unparsable"
        Chem.SanitizeMol(mol)
        Chem.RemoveHs(mol)
    except Exception as e:  # noqa: BLE001 - report whatever RDKit raised
        return f"{type(e).__name__}: {str(e).splitlines()[0] if str(e) else ''}"
    return "unknown"


def heavy_formulas(smiles: set[str]) -> set[str]:
    out = set()
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        counts = Counter(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
        if counts:
            out.add(formula(counts))
    return out


OB_SNIPPET = (
    "import sys\n"
    "from openbabel import pybel\n"
    "mol = next(pybel.readfile('cif', sys.argv[1]))\n"
    "print(mol.write('smi'))\n"
)


def openbabel_set(obabel: str, path: str) -> set[str] | None:
    """Open Babel's SMILES for the CIF: `obabel FILE -osmi`, or with
    `--obabel python` the same reader through the `openbabel` Python
    package. 60 s limit per file."""
    cmd = [sys.executable, "-c", OB_SNIPPET, path] if obabel == "python" else [obabel, path, "-osmi"]
    try:
        run = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    except subprocess.TimeoutExpired:
        return None
    if run.returncode != 0:
        return None
    line = run.stdout.strip().split("\n")[0].split("\t")[0] if run.stdout.strip() else ""
    if not line:
        return None
    out = set()
    for frag in line.split("."):
        c = canonical(frag)
        if c is None:
            return None
        out.add(c)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("dump")
    ap.add_argument("--obabel")
    ap.add_argument("--out")
    args = ap.parse_args()
    rows = [json.loads(l) for l in Path(args.dump).read_text().splitlines() if l.strip()]
    if not rows:
        ap.error('dump contains no result rows')
    if args.out:
        output = Path(args.out)
        inputs = [Path(args.dump), *(Path(row['file']) for row in rows)]
        for source in inputs:
            if (source.resolve() == output.resolve()
                    or (source.exists() and output.exists() and os.path.samefile(source, output))):
                ap.error('output must be distinct from the dump and CIF inputs')
    stats: Counter[str] = Counter()
    details = []
    for r in rows:
        name = Path(r["file"]).name
        d = {"file": name, "source_path": r["file"]}
        if "error" in r:
            stats["error"] += 1
            stats["error: " + r["error"].split(" ")[0]] += 1
            d["error"] = r["error"]
            details.append(d)
            continue
        stats["read"] += 1
        if r["extended"]:
            stats["has_extended"] += 1
        heavy = set()
        smiles = set()
        valid = True
        for m in r["molecules"]:
            counts = {e: n for e, n in m["elements"].items() if e != "H"}
            if counts:
                heavy.add(formula(counts))
            c = canonical(m["smiles"])
            if c is None:
                valid = False
                d.setdefault("invalid", []).append(
                    {"smiles": m["smiles"], "why": invalid_reason(m["smiles"])}
                )
            else:
                smiles.add(c)
        d["chematic"] = sorted(smiles)
        # Preserve the pre-registered all-files validity metric while exposing
        # the vacuous case where there was no molecule to validate.
        stats["rdkit_valid" if valid else "rdkit_invalid"] += 1
        if not r["molecules"]:
            stats["rdkit_empty"] += 1
            d["rdkit_empty"] = True
        else:
            stats["rdkit_nonempty_valid" if valid else "rdkit_nonempty_invalid"] += 1
        if not valid:
            d["rdkit_invalid"] = True
        text = Path(r["file"]).read_text(errors="replace")
        moiety = moiety_formulas(text)
        checked = moiety is not None and not r["extended"]
        if r['extended']:
            stats['moiety_unchecked_extended'] += 1
        elif moiety is None:
            stats['moiety_unchecked_no_formula'] += 1
        if checked:
            stats["moiety_checked"] += 1
            if moiety == heavy:
                stats["moiety_equal"] += 1
            else:
                d["moiety_diff"] = {"cif": sorted(moiety), "chematic": sorted(heavy)}
        if args.obabel and not r["extended"]:
            ob = openbabel_set(args.obabel, r["file"])
            if ob is None:
                stats["openbabel_failed"] += 1
                if checked:
                    stats["openbabel_moiety_unreadable"] += 1
            else:
                stats["openbabel_checked"] += 1
                if ob == smiles:
                    stats["openbabel_equal"] += 1
                else:
                    d["openbabel_diff"] = {"openbabel": sorted(ob)}
                if checked:
                    stats["openbabel_moiety_equal" if heavy_formulas(ob) == moiety else "openbabel_moiety_differ"] += 1
        details.append(d)
    summary = dict(sorted(stats.items()))
    print(json.dumps(summary, indent=1))
    if args.out:
        Path(args.out).write_text(json.dumps({"summary": summary, "files": details}, indent=1))


if __name__ == "__main__":
    main()
