#!/usr/bin/env python3
"""Check the structure of ``Mol.generate_3d`` coordinates against RDKit.

The molecules are the rows of the rdkit-js browser corpus, fixed before any
result was looked at: every eighth row by default (1,250), all of them with
``--step 1``. For each, RDKit reads stereochemistry back from the
coordinates, and the heavy-atom geometry is bounded. RDKit's own ETKDG
coordinates of the same molecules get the same check as the reference.

    python scripts/validation/check_3d_structure.py [--step N] [--json report.json]

Fails when chematic has more failing molecules than RDKit plus 0.5% of the set.
"""

from __future__ import annotations

import argparse
import collections
import json
import math
import sys
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

CORPUS = Path(__file__).resolve().parents[2] / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
STEP = 8
BOND_RANGE = (0.85, 2.8)
CLASH = 1.5


def geometry_problems(mol, xyz) -> list[str]:
    problems = []
    if len(xyz) != mol.GetNumAtoms():
        return ["atom count"]
    if not all(math.isfinite(v) for point in xyz for v in point):
        return ["non-finite"]
    topology = Chem.GetDistanceMatrix(mol)
    for i in range(mol.GetNumAtoms()):
        for j in range(i + 1, mol.GetNumAtoms()):
            separation = topology[i][j]
            if separation == 1 and not BOND_RANGE[0] <= math.dist(xyz[i], xyz[j]) <= BOND_RANGE[1]:
                problems.append("bond length")
            elif 3 <= separation < 1e6 and math.dist(xyz[i], xyz[j]) < CLASH:
                problems.append("clash")
    return sorted(set(problems))


def stereo(mol) -> tuple:
    centres = {i: code for i, code in Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)}
    bonds = {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds()
             if b.GetStereo() != Chem.BondStereo.STEREONONE}
    return centres, bonds


def stereo_problems(mol, xyz) -> list[str]:
    """Specified centres and double bonds that the coordinates do not keep."""
    centres, bonds = stereo(mol)
    if not centres and not bonds:
        return []
    read = Chem.Mol(mol)
    conformer = Chem.Conformer(read.GetNumAtoms())
    for i, point in enumerate(xyz):
        conformer.SetAtomPosition(i, Point3D(*point))
    read.RemoveAllConformers()
    read.AddConformer(conformer)
    Chem.AssignStereochemistryFrom3D(read, replaceExistingTags=True)
    Chem.AssignCIPLabels(read)
    found_centres = {i: a.GetPropsAsDict().get("_CIPCode") for i, a in enumerate(read.GetAtoms())}
    found_bonds = stereo(read)[1]
    out = []
    if any(code in "RSrs" and found_centres.get(i) != code for i, code in centres.items()):
        out.append("chirality")
    if any(found_bonds.get(i) != value for i, value in bonds.items()):
        out.append("double bond")
    return out


def chematic_xyz(smiles: str):
    return chematic.from_smiles(smiles).generate_3d()


def rdkit_xyz(mol):
    with_h = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(with_h, randomSeed=42) != 0:
        return None
    return [list(with_h.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--json", type=Path)
    parser.add_argument("--step", type=int, default=STEP, help="take every Nth row")
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    rows = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()][::args.step]
    totals = {"chematic": collections.Counter(), "rdkit": collections.Counter()}
    failing = {"chematic": [], "rdkit": []}
    checked = 0
    for smiles in rows:
        mol = Chem.MolFromSmiles(smiles)
        # Explicit hydrogen atoms would break the atom correspondence.
        if mol is None or mol.GetNumAtoms() != chematic.from_smiles(smiles).heavy_atoms:
            continue
        checked += 1
        for side in totals:
            try:
                xyz = chematic_xyz(smiles) if side == "chematic" else rdkit_xyz(mol)
            except Exception:
                xyz = None
            problems = ["no coordinates"] if xyz is None else (
                geometry_problems(mol, xyz) + stereo_problems(mol, xyz))
            totals[side].update(problems)
            if problems:
                failing[side].append([smiles, problems])
    report = {"molecules": checked, "rdkit_version": Chem.rdBase.rdkitVersion,
              "failing_molecules": {k: len(v) for k, v in failing.items()},
              "problems": {k: dict(v) for k, v in totals.items()}}
    print(json.dumps(report))
    if args.json:
        args.json.write_text(json.dumps({**report, "failing": failing}, indent=1) + "\n")
    allowed = report["failing_molecules"]["rdkit"] + checked // 200
    return 0 if checked >= 1000 and report["failing_molecules"]["chematic"] <= allowed else 1


if __name__ == "__main__":
    sys.exit(main())
