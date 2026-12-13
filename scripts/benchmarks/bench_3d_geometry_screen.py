#!/usr/bin/env python3
"""Screen selected 3D conformers for declared stereo and close heavy atoms.

This is an RDKit-based diagnostic, not an independent validation of every
geometric feature. It only checks declared stereo and heavy-atom pairs at
least four graph bonds apart. Explicit H coordinates are not available in
the PDB benchmark's selected output.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import sys

import bench_3d_pdb_recent as bench
from platinum_stereo_strict import stereo_violations_strict
import platinum_stereo_strict

ARMS = ("rdkit-v3-postmin10", "chematic-compact10")


def graph_matches(smiles):
    """Check the index mapping used to interpret chematic coordinates."""
    import chematic
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("RDKit could not parse the input")
    other = chematic.from_smiles(smiles)
    atoms = [a.GetAtomicNum() for a in mol.GetAtoms()]
    if atoms != [a[1] for a in other.atom_table]:
        return mol, False
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()))
                   for b in mol.GetBonds())
    other_bonds = sorted((min(b[0], b[1]), max(b[0], b[1]), b[2]) for b in other.bond_table)
    return mol, bonds == other_bonds


def close_heavy_pairs(mol, coords, threshold=0.6):
    """Flag d < threshold * (vdW radius_i + radius_j), excluding <=3 bonds."""
    from rdkit import Chem
    if len(coords) != mol.GetNumAtoms() or any(
            len(p) != 3 or not all(math.isfinite(v) for v in p) for p in coords):
        raise ValueError("invalid coordinates")
    distances = Chem.GetDistanceMatrix(mol)
    table = Chem.GetPeriodicTable()
    pairs = []
    for i in range(mol.GetNumAtoms()):
        ai = mol.GetAtomWithIdx(i)
        if ai.GetAtomicNum() <= 1:
            continue
        for j in range(i):
            aj = mol.GetAtomWithIdx(j)
            if aj.GetAtomicNum() <= 1 or distances[i, j] < 4:
                continue
            cutoff = threshold * (table.GetRvdw(ai.GetAtomicNum()) + table.GetRvdw(aj.GetAtomicNum()))
            distance = math.dist(coords[i], coords[j])
            if distance < cutoff:
                pairs.append({"atoms": [j, i], "distance": distance, "cutoff": cutoff})
    return pairs


def geometry(mol, conformers):
    stereo = stereo_violations_strict(mol, conformers)
    return [{"stereo": result, "close_heavy_pairs": close_heavy_pairs(mol, coords)}
            for result, coords in zip(stereo, conformers, strict=True)]


def main():
    from rdkit import Chem, RDLogger, rdBase
    import chematic
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sdf", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--confs", type=int, default=50)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--timeout", type=float, default=120)
    args = parser.parse_args()
    if args.confs <= 0 or args.timeout <= 0:
        parser.error("candidate count and timeout must be positive")
    os.environ["RAYON_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    RDLogger.DisableLog("rdApp.*")
    refs = list(Chem.SDMolSupplier(str(args.sdf)))
    if not refs or any(m is None for m in refs):
        parser.error("empty or unreadable SDF")
    rows = []
    for ref in refs:
        smiles = ref.GetProp("smiles")
        row = {"name": ref.GetProp("_Name"), "smiles": smiles, "arms": {}}
        try:
            mol, same_graph = graph_matches(smiles)
            row["declared_atoms"] = [a.GetIdx() for a in mol.GetAtoms()
                                     if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
            row["declared_bonds"] = [b.GetIdx() for b in mol.GetBonds()
                                     if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                                                          Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)]
            if not same_graph:
                row["error"] = "atom order or bond representation differs between engines"
            else:
                for arm in ARMS:
                    output = bench.run(arm, row, args.confs, args.timeout, args.seed)
                    entry = {"outcome": output["outcome"], "force_field": output.get("ff"),
                             "error": output.get("error")}
                    if output["outcome"] == "ok":
                        entry["conformers"] = geometry(mol, output["optimized"])
                        entry["converged"] = sum(status == 0 for status in output["status"])
                    row["arms"][arm] = entry
        except Exception as error:
            row["error"] = f"{type(error).__name__}: {error}"
        rows.append(row)
        print(row["name"], row.get("error") or {a: row["arms"][a]["outcome"] for a in ARMS},
              file=sys.stderr, flush=True)
    counts = {}
    for arm in ARMS:
        tally = Counter()
        for row in rows:
            if "error" in row:
                tally["row_error"] += 1
                continue
            output = row["arms"][arm]
            tally[output["outcome"]] += 1
            for item in output.get("conformers", []):
                s = item["stereo"]
                tally["conformers"] += 1
                tally["contradicted"] += bool(s["violated_atoms"] or s["violated_bonds"])
                tally["unevaluable"] += bool(s["unevaluable_atoms"] or s["unevaluable_bonds"])
                tally["close_heavy"] += bool(item["close_heavy_pairs"])
                tally["no_declared_stereo"] += not (row["declared_atoms"] or row["declared_bonds"])
        counts[arm] = dict(tally)
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    result = {"sdf_sha256": sha(args.sdf), "script_sha256": sha(__file__),
              "benchmark_sha256": sha(bench.__file__), "stereo_verifier_sha256": sha(platinum_stereo_strict.__file__),
              "rdkit_extension_sha256": sha(rdBase.__file__),
              "chematic_extension_sha256": sha(chematic.chematic.__file__),
              "python": sys.version, "platform": platform.platform(), "rdkit": rdBase.rdkitVersion,
              "chematic": chematic.__version__, "seed": args.seed, "confs": args.confs,
              "timeout_s": args.timeout, "close_heavy_vdw_fraction": 0.6,
              "minimum_graph_bonds": 4, "summary": counts, "rows": rows}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(counts, sort_keys=True))


if __name__ == "__main__":
    main()
