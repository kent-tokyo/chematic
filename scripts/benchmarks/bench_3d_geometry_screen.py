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
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsAromatic(), a.GetDegree())
             for a in mol.GetAtoms()]
    if atoms != [(a[1], a[2], a[3], a[5]) for a in other.atom_table]:
        return mol, False
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()))
                   for b in mol.GetBonds())
    other_bonds = sorted((min(b[0], b[1]), max(b[0], b[1]), b[2]) for b in other.bond_table)
    return mol, bonds == other_bonds


def close_heavy_pairs(mol, coords, threshold=0.6):
    """Flag d < threshold * (vdW radius_i + radius_j), excluding <=3 bonds."""
    from rdkit import Chem
    if not math.isfinite(threshold) or threshold <= 0:
        raise ValueError("clash threshold must be finite and positive")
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
            if not math.isfinite(cutoff) or not math.isfinite(distance):
                raise ValueError("non-finite clash calculation")
            if distance < cutoff:
                pairs.append({"atoms": [j, i], "distance": distance, "cutoff": cutoff})
    return pairs


def geometry(mol, conformers):
    stereo = stereo_violations_strict(mol, conformers)
    return [{"stereo": result, "close_heavy_pairs": close_heavy_pairs(mol, coords)}
            for result, coords in zip(stereo, conformers, strict=True)]


def validate_success(output, atom_count, max_conformers):
    """Check worker output before treating an arm as successfully assessed."""
    conformers = output.get("optimized")
    statuses = output.get("status")
    if not isinstance(conformers, list) or not conformers or len(conformers) > max_conformers:
        raise ValueError("successful worker has invalid conformer count")
    if not isinstance(statuses, list) or len(statuses) != len(conformers):
        raise ValueError("status count differs from conformer count")
    if any(type(status) is not int for status in statuses):
        raise ValueError("conformer status must be an integer")
    for coords in conformers:
        if not isinstance(coords, (list, tuple)) or len(coords) != atom_count:
            raise ValueError("coordinate count differs from atom count")
        for point in coords:
            if not isinstance(point, (list, tuple)) or len(point) != 3:
                raise ValueError("coordinate must be a 3-vector")
            if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in point):
                raise ValueError("coordinates must be finite numbers")


def evaluate_arm(arm, row, mol, confs, timeout, seed):
    """Keep one arm's errors from erasing the other arm's evidence."""
    try:
        output = bench.run(arm, row, confs, timeout, seed)
        if not isinstance(output, dict) or output.get("outcome") not in (
                "ok", "timeout", "error", "force_field_unsupported", "unsupported", "embedding_failed"):
            raise ValueError("invalid worker outcome")
        if output.get("ff") is not None and not isinstance(output["ff"], str):
            raise ValueError("force field name must be a string")
        if output.get("error") is not None and not isinstance(output["error"], str):
            raise ValueError("worker error must be a string")
        entry = {"outcome": output["outcome"], "force_field": output.get("ff"),
                 "error": output.get("error")}
        if output["outcome"] == "ok":
            validate_success(output, mol.GetNumAtoms(), confs)
            entry["conformers"] = geometry(mol, output["optimized"])
            entry["status"] = output["status"]
            entry["converged"] = sum(status == 0 for status in output["status"])
        return entry
    except Exception as error:
        return {"outcome": "diagnostic_error", "error": f"{type(error).__name__}: {error}"}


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
    if args.confs <= 0 or not math.isfinite(args.timeout) or args.timeout <= 0:
        parser.error("candidate count and finite timeout must be positive")
    if not 0 <= args.seed <= 2_147_483_647:
        parser.error("seed must fit the nonnegative signed 32-bit range")
    if args.sdf.resolve() == args.output.resolve():
        parser.error("output must not overwrite the input SDF")
    os.environ["RAYON_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    RDLogger.DisableLog("rdApp.*")
    refs = list(Chem.SDMolSupplier(str(args.sdf)))
    if not refs or any(m is None for m in refs):
        parser.error("empty or unreadable SDF")
    rows = []
    for ref in refs:
        row = {"name": ref.GetProp("_Name") if ref.HasProp("_Name") else "",
               "smiles": ref.GetProp("smiles") if ref.HasProp("smiles") else "", "arms": {}}
        try:
            if not row["name"].strip() or not row["smiles"].strip():
                raise ValueError("missing molecule name or SMILES")
            mol, same_graph = graph_matches(row["smiles"])
            row["declared_atoms"] = [a.GetIdx() for a in mol.GetAtoms()
                                     if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
            row["declared_bonds"] = [b.GetIdx() for b in mol.GetBonds()
                                     if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                                                          Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)]
            if not same_graph:
                row["error"] = "atom order or bond representation differs between engines"
            else:
                for arm in ARMS:
                    row["arms"][arm] = evaluate_arm(arm, row, mol, args.confs, args.timeout, args.seed)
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
