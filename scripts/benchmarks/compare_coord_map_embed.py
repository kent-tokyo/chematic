#!/usr/bin/env python3
"""Core-constrained embedding, chematic versus RDKit.

For each ``molecule, core`` pair, a template conformer of the molecule is
embedded by RDKit (seed 7) and the core atoms' positions become the
coordinate map. Both toolkits then run

* ``EmbedMolecule(coordMap=..., randomSeed=42)`` versus
  ``Mol.rdkit_embed_with_coord_map``: largest coordinate difference and the
  largest error of a mapped pair distance (``pair_error``), and
* ``AllChem.ConstrainedEmbed`` (seed 2342, with and without tethers) versus
  ``Mol.rdkit_constrained_embed``: largest coordinate difference and
  ``EmbedRMS``.

Raw ETKDG coordinates are not bit-exact between the two (see the 3D-by-
category record), so ``pair_error`` and ``EmbedRMS`` are the comparable
quantities; coordinate differences show where the runs stay identical.
"""

from __future__ import annotations

import argparse
import json
import os
import platform

os.environ.setdefault("RAYON_NUM_THREADS", "1")

import chematic  # noqa: E402
import numpy as np  # noqa: E402
import rdkit  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402
from rdkit.Geometry import Point3D  # noqa: E402

RDLogger.DisableLog("rdApp.*")

CASES = [
    ("c1ccccc1CCO", "c1ccccc1"),
    ("c1ccccc1C(=O)NCC", "c1ccccc1C(=O)N"),
    ("CC(=O)Nc1ccc(O)cc1", "c1ccccc1"),
    ("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "c1ccccc1"),
    ("OC(=O)c1ccccc1OC(C)=O", "c1ccccc1C(=O)O"),
    ("CN1CCC[C@H]1c1cccnc1", "c1cccnc1"),
    ("c1ccc2[nH]ccc2c1CCN", "c1ccc2[nH]ccc2c1"),
    ("CCOC(=O)C1CCN(C)CC1", "C1CCNCC1"),
    ("C/C=C/c1ccccc1", "C/C=C/c1ccccc1"),
    ("CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O", "C1CCC2CCCC2C1"),
    ("COc1ccc2nc(S(=O)Cc3ncc(C)c(OC)c3C)[nH]c2c1", "c1ccc2[nH]cnc2c1"),
    ("CC(C)NCC(O)COc1cccc2ccccc12", "c1cccc2ccccc12"),
]


def positions(mol):
    return np.array(mol.GetConformer().GetPositions())


def pair_error(coords, coord_map):
    atoms = sorted(coord_map)
    return max(
        abs(np.linalg.norm(coords[i] - coords[j]) - np.linalg.norm(np.subtract(coord_map[i], coord_map[j])))
        for k, i in enumerate(atoms)
        for j in atoms[k + 1:]
    )


def run(smiles, core_smiles):
    mh = Chem.AddHs(Chem.MolFromSmiles(smiles))
    template = Chem.Mol(mh)
    AllChem.EmbedMolecule(template, randomSeed=7)
    core = Chem.MolFromSmiles(core_smiles)
    match = mh.GetSubstructMatch(core)
    conf = Chem.Conformer(core.GetNumAtoms())
    for k, i in enumerate(match):
        conf.SetAtomPosition(k, template.GetConformer().GetAtomPosition(i))
    core.AddConformer(conf)
    coord_map = {i: tuple(core.GetConformer().GetAtomPosition(k)) for k, i in enumerate(match)}

    ours_mol = chematic.from_smiles(smiles).add_hydrogens()
    if [a[1] for a in ours_mol.atom_table] != [a.GetAtomicNum() for a in mh.GetAtoms()]:
        raise ValueError("atom order differs from RDKit AddHs")
    theirs = Chem.Mol(mh)
    AllChem.EmbedMolecule(theirs, coordMap={i: Point3D(*p) for i, p in coord_map.items()},
                          randomSeed=42)
    ours = np.array(ours_mol.rdkit_embed_with_coord_map(coord_map, random_seed=42))
    row = {
        "smiles": smiles,
        "core": core_smiles,
        "mapped_atoms": len(coord_map),
        "embed": {
            "max_coord_diff": float(np.abs(ours - positions(theirs)).max()),
            "pair_error": {"chematic": float(pair_error(ours, coord_map)),
                           "rdkit": float(pair_error(positions(theirs), coord_map))},
        },
    }
    for tethers in (True, False):
        theirs = Chem.Mol(mh)
        AllChem.ConstrainedEmbed(theirs, core, useTethers=tethers)
        coords, rms = ours_mol.rdkit_constrained_embed(coord_map, use_tethers=tethers)
        row["constrained_tethers" if tethers else "constrained_distances"] = {
            "max_coord_diff": float(np.abs(np.array(coords) - positions(theirs)).max()),
            "embed_rms": {"chematic": rms, "rdkit": float(theirs.GetProp("EmbedRMS"))},
        }
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    rows = [run(*case) for case in CASES]
    report = {
        "versions": {"chematic": chematic.__version__, "rdkit": rdkit.__version__,
                     "python": platform.python_version(), "machine": platform.machine()},
        "rows": rows,
    }
    with open(args.output, "w") as fh:
        json.dump(report, fh, indent=1)
        fh.write("\n")
    for r in rows:
        print(json.dumps(r))


if __name__ == "__main__":
    main()
