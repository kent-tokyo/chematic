#!/usr/bin/env python3
"""Stereo through chematic's drawing-format conversions, read back by RDKit.

For each source SMILES, chematic's format hub (``chematic.convert``) writes
and rewrites ChemDraw CDXML/CDX and MDL MOL; RDKit reads every output and
its canonical isomeric SMILES must equal RDKit's canonical SMILES of the
source. Lanes:

* ``smi_cdxml``      SMILES -> CDXML
* ``smi_cdx_cdxml``  SMILES -> CDX -> CDXML (the evaluator's 1.3.2 0/4 path)
* ``cdxml_cdxml``    SMILES -> CDXML -> CDXML
* ``smi_mol``        SMILES -> MOL
* ``mol_cdxml``      SMILES -> MOL -> CDXML
* ``cdxml_mol``      SMILES -> CDXML -> MOL

A molecule is *expressible* when RDKit's own MOL round trip
(``MolToMolBlock`` -> ``MolFromMolBlock``) gives back its canonical SMILES;
the pass condition counts expressible molecules only and the others are
reported separately. Molecules without any stereo are skipped.
"""
import argparse
import base64
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")

LANES = ["smi_cdxml", "smi_cdx_cdxml", "cdxml_cdxml", "smi_mol", "mol_cdxml", "cdxml_mol"]


def rdkit_cdxml(text):
    mols = Chem.MolsFromCDXML(text)
    if len(mols) != 1 or mols[0] is None:
        raise ValueError(f"RDKit read {len(mols)} molecules")
    return Chem.MolToSmiles(mols[0])


def rdkit_mol(text):
    block = text.split("$$$$")[0]
    mol = Chem.MolFromMolBlock(block)
    if mol is None:
        raise ValueError("RDKit could not read the MOL block")
    return Chem.MolToSmiles(mol)


def outputs(smiles):
    """Each lane's output text and the RDKit reader for it."""
    smi_cdxml = chematic.convert(smiles, "smi", "cdxml")
    # CDX through the text API (base64), which every 1.3.x release accepts.
    cdx = chematic.convert(smiles, "smi", "cdx")
    base64.b64decode(cdx)
    smi_mol = chematic.convert(smiles, "smi", "sdf")
    return {
        "smi_cdxml": (rdkit_cdxml, lambda: smi_cdxml),
        "smi_cdx_cdxml": (rdkit_cdxml, lambda: chematic.convert(cdx, "cdx", "cdxml")),
        "cdxml_cdxml": (rdkit_cdxml, lambda: chematic.convert(smi_cdxml, "cdxml", "cdxml")),
        "smi_mol": (rdkit_mol, lambda: smi_mol),
        "mol_cdxml": (rdkit_cdxml, lambda: chematic.convert(smi_mol, "sdf", "cdxml")),
        "cdxml_mol": (rdkit_mol, lambda: chematic.convert(smi_cdxml, "cdxml", "sdf")),
    }


def has_stereo(mol):
    return "@" in Chem.MolToSmiles(mol) or "/" in Chem.MolToSmiles(mol) or "\\" in Chem.MolToSmiles(mol)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", help="JSON with rows[].smiles (fetch_ccd_stereo_set.py)")
    ap.add_argument("--smi", help="SMILES file, first column")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if args.manifest:
        sources = [(r.get("comp_id", str(i)), r["smiles"])
                   for i, r in enumerate(json.load(open(args.manifest))["rows"])]
    else:
        sources = [(str(i), line.split()[0]) for i, line in enumerate(open(args.smi)) if line.split()]
    rows = []
    counts = {"sources": len(sources), "no_stereo": 0, "unparsed": 0, "expressible": 0,
              "not_expressible": 0}
    for key, smiles in sources:
        ref = Chem.MolFromSmiles(smiles)
        if ref is None:
            counts["unparsed"] += 1
            continue
        if not has_stereo(ref):
            counts["no_stereo"] += 1
            continue
        want = Chem.MolToSmiles(ref)
        back = Chem.MolFromMolBlock(Chem.MolToMolBlock(ref))
        expressible = back is not None and Chem.MolToSmiles(back) == want
        counts["expressible" if expressible else "not_expressible"] += 1
        row = {"id": key, "smiles": want, "expressible": expressible, "lanes": {}}
        try:
            lanes = outputs(want)
        except Exception as exc:  # a refusal fails every lane
            lanes = None
            error = f"{type(exc).__name__}: {exc}"
        for lane in LANES:
            if lanes is None:
                row["lanes"][lane] = {"outcome": "error", "error": error}
                continue
            reader, produce = lanes[lane]
            try:
                got = reader(produce())
                row["lanes"][lane] = {"outcome": "match" if got == want else "mismatch",
                                      **({} if got == want else {"rdkit": got})}
            except Exception as exc:
                row["lanes"][lane] = {"outcome": "error", "error": f"{type(exc).__name__}: {exc}"}
        rows.append(row)
    summary = {}
    for group, keep in [("expressible", True), ("not_expressible", False)]:
        summary[group] = {lane: {o: sum(r["lanes"][lane]["outcome"] == o for r in rows
                                         if r["expressible"] == keep)
                                 for o in ["match", "mismatch", "error"]} for lane in LANES}
    failing = sum(summary["expressible"][lane]["mismatch"] + summary["expressible"][lane]["error"]
                  for lane in LANES)
    result = {"chematic": chematic.__version__, "rdkit": rdBase.rdkitVersion,
              "python": platform.python_version(), "platform": platform.platform(),
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "counts": counts, "summary": summary, "pass": failing == 0,
              "rows": [r for r in rows if any(v["outcome"] != "match" for v in r["lanes"].values())]}
    args.output.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"chematic": chematic.__version__, "counts": counts,
                      "expressible": summary["expressible"], "pass": failing == 0}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
