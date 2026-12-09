#!/usr/bin/env python3
"""2D layout quality of chematic, RDKit and Indigo on the same molecules.

Each row is laid out by chematic (``Mol.depict_data()``), RDKit
(``rdDepictor.Compute2DCoords``) and Indigo (``IndigoObject.layout()``),
scaled to a median bond length of 1 and scored with the metrics of
``layout_2d_quality_vs_rdkit.py`` (which this script imports):

* ``clashes``: non-bonded atom pairs closer than 0.4 bond lengths;
* ``crossings``: pairs of bonds without a common atom that intersect;
* ``bond_dev``: the largest |bond length - 1|;
* ``narrow_branches``: acyclic three-connected atoms with two bonds drawn
  less than 90 degrees apart.

A row is kept only when all three engines read it with RDKit's atom count
(so atom indices agree); rows dropped are counted per reason.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import chematic
from indigo import Indigo
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdDepictor, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
_spec = importlib.util.spec_from_file_location(
    "layout_2d_quality_vs_rdkit", Path(__file__).with_name("layout_2d_quality_vs_rdkit.py")
)
_q = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_q)
ENGINES = ("chematic", "rdkit", "indigo")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--corpus", type=Path, required=True, help="SMILES first on each line")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--rows-output", type=Path, required=True)
    args = ap.parse_args()
    ind = Indigo()
    rows, dropped = [], {"rdkit_unreadable": 0, "chematic_unreadable": 0, "indigo_unreadable": 0, "atom_count": 0}
    for i, line in enumerate(args.corpus.read_text().splitlines()):
        smi = line.split()[0] if line.strip() else ""
        m = Chem.MolFromSmiles(smi)
        if m is None:
            dropped["rdkit_unreadable"] += 1
            continue
        try:
            d = chematic.from_smiles(smi).depict_data()
        except Exception:  # noqa: BLE001 - counted
            dropped["chematic_unreadable"] += 1
            continue
        try:
            im = ind.loadMolecule(smi)
            im.layout()
        except Exception:  # noqa: BLE001 - counted
            dropped["indigo_unreadable"] += 1
            continue
        if len(d["atoms"]) != m.GetNumAtoms() or im.countAtoms() != m.GetNumAtoms():
            dropped["atom_count"] += 1
            continue
        branch = [a.GetIdx() for a in m.GetAtoms() if a.GetDegree() == 3 and not a.IsInRing()]
        rdDepictor.Compute2DCoords(m)
        conf = m.GetConformer()
        rows.append({
            "row": i,
            "smiles": smi,
            "bridged": rdMolDescriptors.CalcNumBridgeheadAtoms(m) > 0,
            "chematic": _q.score(
                [(a["x"], a["y"]) for a in d["atoms"]],
                [(b["atom1"], b["atom2"]) for b in d["bonds"]],
                branch,
            ),
            "rdkit": _q.score(
                [(conf.GetAtomPosition(k).x, conf.GetAtomPosition(k).y) for k in range(m.GetNumAtoms())],
                [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()],
                branch,
            ),
            "indigo": _q.score(
                [tuple(a.xyz()[:2]) for a in im.iterateAtoms()],
                [(b.source().index(), b.destination().index()) for b in im.iterateBonds()],
                branch,
            ),
        })
    args.rows_output.write_text("".join(json.dumps(r) + "\n" for r in rows))

    def tally(subset):
        out = {"rows": len(subset)}
        for e in ENGINES:
            s = [r[e] for r in subset]
            out[e] = {
                "clean": sum(x["clashes"] == 0 and x["crossings"] == 0 for x in s),
                "with_clash": sum(x["clashes"] > 0 for x in s),
                "with_crossing": sum(x["crossings"] > 0 for x in s),
                "bond_dev_over_0.2": sum(x["bond_dev"] > 0.2 for x in s),
                "with_narrow_branch": sum(x["narrow_branches"] > 0 for x in s),
            }
        return out

    report = {
        "schema": "layout-2d-quality-three-engines/v1",
        "chematic": chematic.__version__,
        "rdkit": rdBase.rdkitVersion,
        "indigo": ind.version(),
        "dropped": dropped,
        "all": tally(rows),
        "bridged": tally([r for r in rows if r["bridged"]]),
        "not_bridged": tally([r for r in rows if not r["bridged"]]),
    }
    args.output.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
