"""Standard InChI / InChIKey through the distributed artifacts: Python wheel,
CLI binary and WASM package must return the same identifiers.

For each SMILES the script collects:

* Python wheel: ``Mol.standard_inchi`` / ``Mol.standard_inchikey`` and the
  conversion hub ``chematic.convert(smi, "smiles", "inchi")``;
* CLI: ``chematic convert --input-format smiles --output-format inchi`` and
  ``... --output-format inchikey`` (chunks of 500; a chunk that fails is
  rerun one molecule at a time);
* WASM (nodejs): ``standard_inchi_from_smiles``,
  ``standard_inchikey_from_smiles`` and ``convert_formats`` to ``inchi``.

A molecule ``matches`` when all InChIs are equal and all InChIKeys are equal
(the artifacts must also refuse the same inputs, recorded separately as
shared refusals). At least one input must produce agreed identifiers.
The pure-Rust, non-standard identifiers (``Mol.inchi`` / ``Mol.inchikey`` and
WASM ``inchi_from_smiles`` / ``inchikey_from_smiles``) are also compared and
checked for the non-standard marks: ``InChI=1/`` and a
key whose second block ends in ``NA``. RDKit ``MolToInchi`` of the same
SMILES is an outside check (informational: RDKit sanitizes the SMILES, see
``standard_inchi_rdkit_smiles_model``).

Usage:
  python distributed_standard_inchi_parity.py --smi FILE [FILE ...] \
      --cli target/release/chematic --wasm-pkg crates/chematic-wasm/pkg-node --output OUT.json
"""

import argparse
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger
from rdkit import __version__ as rdkit_version

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
ERR = "error"
CHUNK = 500


def first_tokens(text):
    return [line.split()[0] for line in text.splitlines() if line.strip()]


def guard(f):
    try:
        return f()
    except Exception:  # noqa: BLE001 - any refusal is recorded as "error"
        return ERR


def via_python(smiles):
    mol = guard(lambda: chematic.from_smiles(smiles))
    if mol == ERR:
        return {k: ERR for k in ("inchi", "key", "hub", "nonstandard", "nonstandard_key")}
    return {
        "inchi": guard(lambda: mol.standard_inchi),
        "key": guard(lambda: mol.standard_inchikey),
        "hub": guard(lambda: first_tokens(chematic.convert(smiles + "\n", "smiles", "inchi"))[0]),
        "nonstandard": guard(lambda: mol.inchi),
        "nonstandard_key": guard(lambda: mol.inchikey),
    }


def cli_convert(cli, smiles_list, fmt):
    """One value per SMILES, ``error`` where the CLI refuses it."""
    p = subprocess.run([cli, "convert", "--input-format", "smiles", "--output-format", fmt],
                       input="".join(s + "\n" for s in smiles_list), capture_output=True,
                       text=True, check=False)
    if p.returncode == 0:
        out = first_tokens(p.stdout)
        if len(out) == len(smiles_list):
            return out
    if len(smiles_list) == 1:
        return [ERR]
    return [v for s in smiles_list for v in cli_convert(cli, [s], fmt)]


def via_cli(cli, smiles):
    inchi, key = [], []
    for i in range(0, len(smiles), CHUNK):
        part = smiles[i:i + CHUNK]
        inchi += cli_convert(cli, part, "inchi")
        key += cli_convert(cli, part, "inchikey")
    return [{"inchi": a, "key": b} for a, b in zip(inchi, key)]


def via_wasm(pkg, smiles):
    p = subprocess.run(["node", str(HERE / "standard_inchi_wasm_batch.cjs"), pkg],
                       input=json.dumps(smiles), capture_output=True, text=True, check=True)
    # inchi_from_smiles / inchikey_from_smiles report a parse error as a
    # returned "error:..." string instead of throwing.
    return [{k: (ERR if isinstance(v, dict) or v.startswith("error:") else v) for k, v in r.items()}
            for r in json.loads(p.stdout)]


def via_rdkit(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ERR
    return Chem.MolToInchi(mol) or ERR


def nonstandard_marked(inchi, key):
    if inchi == ERR:
        return True
    return inchi.startswith("InChI=1/") and key != ERR and key.split("-")[1].endswith("NA")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--smi", required=True, nargs="+")
    ap.add_argument("--cli", required=True)
    ap.add_argument("--wasm-pkg", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    smiles, sources = [], []
    for path in args.smi:
        for n, line in enumerate(Path(path).read_text().splitlines()):
            if line.strip():
                smiles.append(line.split()[0])
                sources.append(f"{path}:{n + 1}")
    if not smiles:
        raise ValueError("the input corpus contains no SMILES")
    wasm = via_wasm(args.wasm_pkg, smiles)
    cli = via_cli(args.cli, smiles)
    if len(wasm) != len(smiles) or len(cli) != len(smiles):
        raise RuntimeError(
            f"expected {len(smiles)} artifact rows, got {len(wasm)} WASM and {len(cli)} CLI"
        )
    rows, counts, rd = [], Counter(), Counter()
    digest = hashlib.sha256()
    for s, src, w, c in zip(smiles, sources, wasm, cli):
        py = via_python(s)
        inchis = {"python": py["inchi"], "python_hub": py["hub"], "cli": c["inchi"],
                  "wasm": w["inchi"], "wasm_hub": w["hub"]}
        keys = {"python": py["key"], "cli": c["key"], "wasm": w["key"]}
        same = len(set(inchis.values())) == 1 and len(set(keys.values())) == 1
        nonstd_same = (py["nonstandard"], py["nonstandard_key"]) == (w["nonstandard"], w["nonstandard_key"])
        marked = nonstandard_marked(py["nonstandard"], py["nonstandard_key"])
        counts["generated" if py["inchi"] != ERR else "refused"] += 1
        counts["all_artifacts_same"] += same
        counts["generated_artifacts_same"] += same and py["inchi"] != ERR and py["key"] != ERR
        counts["shared_refusals"] += same and py["inchi"] == ERR and py["key"] == ERR
        counts["nonstandard_python_eq_wasm"] += nonstd_same
        counts["nonstandard_marked"] += marked
        if py["inchi"] != ERR:
            counts["nonstandard_differs_from_standard"] += py["nonstandard"] != py["inchi"]
        rdk = via_rdkit(s)
        rd["refused_by_rdkit" if rdk == ERR else "same" if rdk == py["inchi"] else "differs"] += 1
        digest.update(f"{py['inchi']}\t{py['key']}\n".encode())
        if not (same and nonstd_same and marked):
            rows.append({"source": src, "smiles": s, "inchi": inchis, "key": keys,
                         "nonstandard": {"python": [py["nonstandard"], py["nonstandard_key"]],
                                         "wasm": [w["nonstandard"], w["nonstandard_key"]]}})
    summary = {
        "chematic": chematic.__version__,
        "rdkit": rdkit_version,
        "corpora": args.smi,
        "molecules": len(smiles),
        **dict(counts),
        "differing_rows": len(rows),
        "python_standard_output_sha256": digest.hexdigest(),
        "rdkit_moltoinchi_vs_python": dict(rd),
    }
    Path(args.output).write_text(json.dumps({"summary": summary, "rows": rows[:100]}, indent=1))
    print(json.dumps(summary))
    for r in rows[:5]:
        print(json.dumps(r))
    if not counts["generated_artifacts_same"]:
        print("no inputs produced matching standard identifiers", file=sys.stderr)
        return 1
    return 1 if rows else 0


if __name__ == "__main__":
    sys.exit(main())
