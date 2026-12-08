#!/usr/bin/env python3
"""Compare chematic's RDKit-compatible grid shape scores with RDKit.

Protocol: benchmarks/2026-12-08-rdkit-shape-similarity/PROTOCOL.md.

Molecules are written to MOL blocks by RDKit (after the optional centring
below) and read back by both libraries, so both see the same 4-decimal
coordinates. Molecule i is compared with molecule i+1 (the last with the
first) under seven settings; a pair matches only if every score is equal.

Usage:
  bench_rdkit_shape_similarity.py --sdf FILE --center --out result.json
  bench_rdkit_shape_similarity.py --smi FILE --start A --stop B --out result.json
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time

import chematic
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import AllChem
from rdkit.Chem import rdShapeHelpers as sh
from rdkit.Chem import rdMolTransforms
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")
SEED = 0xF00D
FOUR = DataStructs.DiscreteValueType.FOURBITVALUE
SETTINGS = {
    "tanimoto": (lambda a, b: sh.ShapeTanimotoDist(a, b),
                 lambda m1, c1, m2, c2: chematic.rdkit_shape_tanimoto_dist(m1, c1, m2, c2)),
    "protrude": (lambda a, b: sh.ShapeProtrudeDist(a, b),
                 lambda m1, c1, m2, c2: chematic.rdkit_shape_protrude_dist(m1, c1, m2, c2)),
    "protrude_no_reorder": (
        lambda a, b: sh.ShapeProtrudeDist(a, b, allowReordering=False),
        lambda m1, c1, m2, c2: chematic.rdkit_shape_protrude_dist(m1, c1, m2, c2, allow_reordering=False)),
    "tversky_0.3_0.7": (lambda a, b: sh.ShapeTverskyIndex(a, b, 0.3, 0.7),
                        lambda m1, c1, m2, c2: chematic.rdkit_shape_tversky_index(m1, c1, m2, c2, 0.3, 0.7)),
    "tanimoto_with_h": (lambda a, b: sh.ShapeTanimotoDist(a, b, ignoreHs=False),
                        lambda m1, c1, m2, c2: chematic.rdkit_shape_tanimoto_dist(m1, c1, m2, c2, ignore_hs=False)),
    "tanimoto_custom_grid": (
        lambda a, b: sh.ShapeTanimotoDist(a, b, gridSpacing=0.4, bitsPerPoint=FOUR, maxLayers=2, vdwScale=1.0, stepSize=0.3),
        lambda m1, c1, m2, c2: chematic.rdkit_shape_tanimoto_dist(
            m1, c1, m2, c2, grid_spacing=0.4, bits_per_point=4, max_layers=2, vdw_scale=1.0, step_size=0.3)),
    "self": (lambda a, b: sh.ShapeTanimotoDist(a, a),
             lambda m1, c1, m2, c2: chematic.rdkit_shape_tanimoto_dist(m1, c1, m1, c1)),
}


def load(args):
    mols = []
    if args.sdf:
        for mol in Chem.SDMolSupplier(args.sdf, removeHs=False):
            mols.append(mol)
    else:
        with open(args.smi, encoding="utf-8") as fh:
            for i, line in enumerate(fh):
                if i < args.start:
                    continue
                if i >= args.stop:
                    break
                smi = line.split()[0] if line.strip() else ""
                mol = Chem.MolFromSmiles(smi) if smi else None
                if mol is not None:
                    mol = Chem.AddHs(mol)
                    if AllChem.EmbedMolecule(mol, randomSeed=SEED) != 0:
                        mol = None
                mols.append(mol)
    out = []
    for mol in mols:
        if mol is None or mol.GetNumConformers() == 0 or mol.GetNumHeavyAtoms() == 0:
            continue
        if args.center:
            conf = mol.GetConformer()
            c = rdMolTransforms.ComputeCentroid(conf, ignoreHs=True)
            for i in range(mol.GetNumAtoms()):
                p = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, Point3D(p.x - c.x, p.y - c.y, p.z - c.z))
        block = Chem.MolToMolBlock(mol, forceV3000=mol.GetNumAtoms() > 999)
        rmol = Chem.MolFromMolBlock(block, removeHs=False)
        if rmol is None:
            continue
        cmol = chematic.from_mol_block(block)
        conf = rmol.GetConformer()
        coords = [list(conf.GetAtomPosition(i)) for i in range(rmol.GetNumAtoms())]
        out.append((rmol, cmol, coords))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf")
    ap.add_argument("--smi")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, default=10**9)
    ap.add_argument("--center", action="store_true", help="move each molecule's heavy-atom centroid to the origin")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if bool(args.sdf) == bool(args.smi):
        ap.error("give exactly one of --sdf / --smi")
    mols = load(args)
    stats = {k: {"pairs": 0, "pairs_differing": 0} for k in SETTINGS}
    examples = []
    seconds = {"rdkit": 0.0, "chematic": 0.0}
    for i, (r1, c1, x1) in enumerate(mols):
        r2, c2, x2 = mols[(i + 1) % len(mols)]
        for name, (rd_fn, ch_fn) in SETTINGS.items():
            t0 = time.perf_counter()
            exp = rd_fn(r1, r2)
            t1 = time.perf_counter()
            got = ch_fn(c1, x1, c2, x2)
            t2 = time.perf_counter()
            seconds["rdkit"] += t1 - t0
            seconds["chematic"] += t2 - t1
            stats[name]["pairs"] += 1
            if got != exp:
                stats[name]["pairs_differing"] += 1
                if len(examples) < 50:
                    examples.append({"pair": i, "setting": name, "chematic": got, "rdkit": exp})
    result = {
        "protocol": "benchmarks/2026-12-08-rdkit-shape-similarity/PROTOCOL.md",
        "input": args.sdf or f"{args.smi}[{args.start}:{args.stop}]",
        "centered": args.center,
        "rdkit": rdBase.rdkitVersion,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "molecules": len(mols),
        "settings": stats,
        "seconds": {k: round(v, 3) for k, v in seconds.items()},
        "examples": examples,
        "pass": all(s["pairs_differing"] == 0 for s in stats.values()),
    }
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")
    print(json.dumps({k: result[k] for k in ("input", "molecules", "settings", "seconds", "pass")}, indent=2))
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
