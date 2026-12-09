"""Checked MOL2 conversion through the distributed artifacts: Python wheel,
CLI binary and WASM package must return the same result.

For each SMILES: Python ``chematic.convert_to_mol2_checked(text, "smiles")``,
``chematic convert --input-format smiles --output-format mol2 --checked`` and
WASM ``convert_to_mol2_checked_json`` (defaults: seed 42, 2 seeds, V2000
fallback). A molecule ``matches`` when the three JSON results are equal
(format, method, reason, text and counts), with decimal numbers in the record texts compared to
1e-4 (Å): the WASM build's math library can differ from the native one in the
last bits of 2D layout coordinates, which the MOL2 writer prints at full
precision. Exact text equality is counted separately. As an outside check, each output
record is read with RDKit and its canonical isomeric SMILES compared with
RDKit's for the input (``rdkit_same``); this is informational.

Usage:
  python distributed_mol2_checked_parity.py --smi FILE [--start A --stop B] \
      --cli target/release/chematic --wasm-pkg crates/chematic-wasm/pkg-node --output OUT.json
"""

import argparse
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent


def _num(token):
    try:
        return float(token) if "." in token else None
    except ValueError:
        return None


def same_text(a, b, tol=1e-4):
    """Texts equal token by token, decimal numbers within ``tol``."""
    if a == b:
        return True
    if not isinstance(a, str) or not isinstance(b, str):
        return False
    ta, tb = a.split(), b.split()
    if len(ta) != len(tb):
        return False
    for x, y in zip(ta, tb):
        if x == y:
            continue
        fx, fy = _num(x), _num(y)
        if fx is None or fy is None or abs(fx - fy) > tol:
            return False
    return True


def equivalent(a, b):
    """Results equal, record and file texts compared with ``same_text``."""
    if a == b:
        return True
    if set(a) != set(b) or "records" not in a or len(a["records"]) != len(b["records"]):
        return False
    if any(a[k] != b[k] for k in a if k not in ("records", "text")) or not same_text(a.get("text"), b.get("text")):
        return False
    for ra, rb in zip(a["records"], b["records"]):
        if set(ra) != set(rb) or any(ra[k] != rb[k] for k in ra if k != "text"):
            return False
        if not same_text(ra.get("text"), rb.get("text")):
            return False
    return True


def via_python(smiles):
    try:
        return chematic.convert_to_mol2_checked(smiles + "\n", "smiles")
    except ValueError as exc:
        return {"error": str(exc)}


def via_cli(cli, smiles):
    p = subprocess.run([cli, "convert", "--input-format", "smiles", "--output-format", "mol2", "--checked"],
                       input=smiles + "\n", capture_output=True, text=True, check=False)
    if p.returncode:
        return {"error": p.stderr.strip()}
    return json.loads(p.stdout)


def via_wasm(pkg, smiles_list):
    p = subprocess.run(["node", str(HERE / "mol2_checked_wasm_batch.cjs"), pkg],
                       input=json.dumps(smiles_list), capture_output=True, text=True, check=True)
    return json.loads(p.stdout)


def rdkit_same(smiles, result):
    if "records" not in result or not result["records"]:
        return None
    rec = result["records"][0]
    if rec.get("text") is None:
        return None
    # Same reading as mol2_checked_convert_differential.py.
    reader = Chem.MolFromMol2Block if rec["format"] == "mol2" else Chem.MolFromMolBlock
    mol = reader(rec["text"])
    ref = Chem.MolFromSmiles(smiles)
    if mol is None or ref is None:
        return False
    return Chem.MolToSmiles(mol) == Chem.MolToSmiles(ref)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--smi", required=True)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, default=10**9)
    ap.add_argument("--cli", required=True)
    ap.add_argument("--wasm-pkg", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    lines = [l.split()[0] for l in Path(args.smi).read_text().splitlines() if l.strip()]
    smiles = lines[args.start:args.stop]
    wasm = via_wasm(args.wasm_pkg, smiles)
    rows, methods, rd, exact = [], Counter(), Counter(), 0
    for i, (s, w) in enumerate(zip(smiles, wasm)):
        py, cli = via_python(s), via_cli(args.cli, s)
        exact += py == cli == w
        same = equivalent(py, cli) and equivalent(py, w)
        rec = (py.get("records") or [{}])[0]
        methods[str(rec.get("method"))] += 1
        rdk = rdkit_same(s, py)
        rd[str(rdk)] += 1
        if not same:
            rows.append({"row": args.start + i, "smiles": s, "python": py, "cli": cli, "wasm": w})
    summary = {
        "chematic": chematic.__version__,
        "molecules": len(smiles),
        "surfaces_differ": len(rows),
        "surfaces_identical_text": exact,
        "methods": dict(methods),
        "rdkit_reads_back_same_smiles": dict(rd),
    }
    Path(args.output).write_text(json.dumps({"summary": summary, "rows": rows[:50]}, indent=1))
    print(json.dumps(summary))
    for r in rows[:3]:
        diff = {}
        for name in ("cli", "wasm"):
            other = r[name]
            if other == r["python"]:
                continue
            if "records" in other and "records" in r["python"]:
                a, b = r["python"]["records"][0], other["records"][0]
                diff[name] = {k: [str(a.get(k))[:300], str(b.get(k))[:300]] for k in set(a) | set(b)
                              if a.get(k) != b.get(k)}
            else:
                diff[name] = str(other)[:300]
        print(json.dumps({"row": r["row"], "smiles": r["smiles"], "differs_from_python": diff}))
    return 1 if rows else 0


if __name__ == "__main__":
    sys.exit(main())
