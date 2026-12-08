"""Avalon fingerprint parity of chematic against RDKit, per input spelling.

RDKit's ``pyAvalonTools.GetAvalonFP`` is not invariant to atom order for a
few molecules (fullerene adducts, porphyrins): the Avalon toolkit works on the
Kekulé structure that ``MolToMolBlock`` writes, and that structure depends on
atom order. A comparison that feeds RDKit one SMILES and chematic another
spelling of the same molecule therefore reports differences that are not
chematic's.

This harness compares both libraries on the *same* input string, for four
spellings of every molecule: the input as given, RDKit canonical SMILES,
RDKit Kekulé SMILES and one RDKit random SMILES (seeded). A molecule is a
``mismatch`` when chematic and RDKit differ on any identical string, and
``rdkit_order_dependent`` (informational) when RDKit's own fingerprint differs
between spellings.

Usage:
  python avalon_rdkit_parity.py --smi CORPUS.smi [--exclude-smi SEEN.smi] --output OUT.json
  python avalon_rdkit_parity.py --manifest SET.json --output OUT.json
"""

import argparse
import json
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Avalon import pyAvalonTools

RDLogger.DisableLog("rdApp.*")
N_BITS = 2048


def rdkit_bits(smiles):
    return sorted(pyAvalonTools.GetAvalonFP(Chem.MolFromSmiles(smiles), N_BITS).GetOnBits())


def chematic_bits(smiles):
    fp = chematic.from_smiles(smiles).rdkit_avalon_fp_numpy(N_BITS)
    return sorted(int(i) for i in fp.nonzero()[0])


def spellings(smiles, mol):
    return {
        "input": smiles,
        "rdkit_canonical": Chem.MolToSmiles(mol),
        "rdkit_kekule": Chem.MolToSmiles(mol, kekuleSmiles=True),
        "rdkit_random": Chem.MolToSmiles(mol, doRandom=True),
    }


def compare(ident, smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"id": ident, "smiles": smiles, "status": "rdkit_rejects"}
    diffs, rdkit_sets = [], set()
    for name, spelling in spellings(smiles, mol).items():
        expected = rdkit_bits(spelling)
        rdkit_sets.add(tuple(expected))
        try:
            got = chematic_bits(spelling)
        except Exception as exc:  # noqa: BLE001 - recorded as a row result
            diffs.append({"spelling": name, "smiles": spelling, "chematic_error": str(exc)})
            continue
        if got != expected:
            diffs.append({
                "spelling": name,
                "smiles": spelling,
                "only_rdkit": sorted(set(expected) - set(got)),
                "only_chematic": sorted(set(got) - set(expected)),
            })
    return {
        "id": ident,
        "smiles": smiles,
        "status": "mismatch" if diffs else "match",
        "rdkit_order_dependent": len(rdkit_sets) > 1,
        "diffs": diffs,
    }


def load(args):
    if args.manifest:
        rows = json.loads(Path(args.manifest).read_text())["rows"]
        return [(r.get("comp_id", str(i)), r["smiles"]) for i, r in enumerate(rows)]
    exclude = set()
    for path in args.exclude_smi:
        exclude |= {line.split()[0] for line in Path(path).read_text().splitlines() if line.strip()}
    lines = [line.split()[0] for line in Path(args.smi).read_text().splitlines() if line.strip()]
    return [(str(i), s) for i, s in enumerate(lines) if s not in exclude]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--smi")
    src.add_argument("--manifest")
    ap.add_argument("--exclude-smi", action="append", default=[])
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    rdBase.SeedRandomNumberGenerator(20261208)

    rows = [compare(i, s) for i, s in load(args)]
    summary = {
        "chematic": chematic.__version__,
        "rdkit": rdBase.rdkitVersion,
        "n_bits": N_BITS,
        "molecules": len(rows),
        "rdkit_rejects": sum(r["status"] == "rdkit_rejects" for r in rows),
        "mismatch": sum(r["status"] == "mismatch" for r in rows),
        "rdkit_order_dependent": sum(r.get("rdkit_order_dependent", False) for r in rows),
    }
    reported = [r for r in rows if r["status"] != "match" or r.get("rdkit_order_dependent")]
    Path(args.output).write_text(json.dumps({"summary": summary, "rows": reported}, indent=1))
    print(json.dumps(summary))
    return 1 if summary["mismatch"] else 0


if __name__ == "__main__":
    sys.exit(main())
