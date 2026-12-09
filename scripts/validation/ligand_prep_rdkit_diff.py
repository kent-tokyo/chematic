#!/usr/bin/env python3
"""Differential harness: chematic ligand-preparation stages vs RDKit.

A docking or modelling pipeline that prepares ligands with RDKit
(``MolFromSmiles`` -> ``AddHs`` -> ``EmbedMolecule`` ->
``ComputeGasteigerCharges``) can move a stage to chematic only after the
two give the same result on the same inputs. This script runs both on one
SMILES list and reports, per molecule and in total:

* ``graph``     the explicit-hydrogen molecule has RDKit's ``AddHs`` atom
                order, elements, formal charges and bonds, so per-atom
                arrays align index for index.
* ``parse``     (wheel only) chematic's RDKit-form SMILES equals RDKit's.
* ``gasteiger`` largest |charge difference| over all atoms, hydrogens
                included (the explicit-H molecule, as docking tools use).
* ``embed``     ``EmbedMolecule(randomSeed=s)`` port vs RDKit: largest
                coordinate difference without alignment, and the Kabsch
                heavy-atom RMSD when the coordinates are not the same.
* ``stereo``    every stereocentre (CIP label) and double bond (E/Z) the
                input specifies is perceived the same from chematic's 3D
                coordinates by RDKit's ``AssignStereochemistryFrom3D``
                (elements that RDKit's own embedding loses in the same check
                are listed, not failed).
* ``undefined_stereo`` unassigned stereocentres in the input, which every
                embedder resolves arbitrarily (the seed makes it repeatable,
                not correct).

Two ways to run chematic:

* the Python wheel (default)::

    pip install chematic rdkit numpy
    python3 scripts/validation/ligand_prep_rdkit_diff.py \\
        --smiles in.smi --output diff.json

* the Rust crates, exactly as a Rust pipeline calls them::

    cargo build --release -p chematic-3d --example ligand_prep_dump
    python3 scripts/validation/ligand_prep_rdkit_diff.py --smiles in.smi \\
        --chematic-bin target/release/examples/ligand_prep_dump --output diff.json

Seeded coordinates are not promised to be identical across platforms or
builds, for either library, so an ``embed`` coordinate difference is
reported, not failed. Exit status is 1 when any graph, parse, Gasteiger
(> --charge-tol) or stereo row fails, so the script can gate a pipeline's CI.
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def read_smiles(path: Path, limit: int | None) -> list[tuple[str, str]]:
    rows = []
    for n, line in enumerate(path.read_text().splitlines()):
        parts = line.split()
        if not parts or parts[0].startswith("#") or parts[0].lower() == "smiles":
            continue
        rows.append((parts[0], parts[1] if len(parts) > 1 else str(n)))
        if limit is not None and len(rows) >= limit:
            break
    return rows


def kabsch_rmsd(a, b) -> float:
    pa, pb = np.asarray(a, float), np.asarray(b, float)
    pa -= pa.mean(0)
    pb -= pb.mean(0)
    u, _s, vt = np.linalg.svd(pa.T @ pb)
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1.0, 1.0, d]) @ vt
    return float(np.sqrt(((pa @ rot - pb) ** 2).sum(1).mean()))


def wheel_stage(smiles: str, seed: int) -> dict:
    """The chematic stages through the Python wheel."""
    import chematic

    try:
        cm = chematic.from_smiles(smiles)
    except Exception as exc:  # noqa: BLE001 - every refusal is recorded
        return {"error": str(exc)[:200]}
    try:
        rdkit_smiles = cm.rdkit_smiles
        mh = cm.rdkit_add_hydrogens()
    except ValueError as exc:  # inputs RDKit's sanitizer refuses as well
        return {"error": str(exc)[:200]}
    out = {
        "rdkit_smiles": rdkit_smiles,
        "z": [a[1] for a in mh.atom_table],
        "charge": list(mh.formal_charge_per_atom()),
        "bonds": [list(b[:2]) for b in mh.bond_table],
        "gasteiger": mh.gasteiger_charges(),
    }
    t = time.perf_counter()
    try:
        out["coords"] = mh.rdkit_embed(random_seed=seed)
    except Exception as exc:  # noqa: BLE001
        out["embed_error"] = str(exc)[:200]
    out["embed_s"] = time.perf_counter() - t
    return out


def binary_stages(binary: Path, smiles: list[str], seed: int) -> list[dict]:
    """The chematic stages through the Rust `ligand_prep_dump` example."""
    t = time.perf_counter()
    proc = subprocess.run(
        [str(binary), str(seed)],
        input="\n".join(smiles) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    rows = [json.loads(line) for line in proc.stdout.splitlines()]
    if len(rows) != len(smiles):
        raise SystemExit(f"{binary} returned {len(rows)} rows for {len(smiles)} inputs")
    per = (time.perf_counter() - t) / max(len(rows), 1)
    for r in rows:
        r["embed_s"] = per  # whole-run mean: parse + H + charges + embed
    return rows


def compare(smiles: str, cm: dict, seed: int) -> dict:
    row: dict = {"smiles": smiles}
    rd = Chem.MolFromSmiles(smiles)
    if rd is None:
        row["status"] = "rdkit_rejects"
        return row
    if "error" in cm:
        row["status"] = "chematic_rejects"
        row["error"] = cm["error"]
        return row

    if "rdkit_smiles" in cm:
        row["parse"] = cm["rdkit_smiles"] == Chem.MolToSmiles(rd)
    row["undefined_stereo"] = sum(
        1
        for c in Chem.FindMolChiralCenters(rd, includeUnassigned=True, useLegacyImplementation=False)
        if c[1] == "?"
    )

    rdh = Chem.AddHs(rd)
    rd_z = [a.GetAtomicNum() for a in rdh.GetAtoms()]
    rd_q = [a.GetFormalCharge() for a in rdh.GetAtoms()]
    rd_b = sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in rdh.GetBonds())
    cm_b = sorted(tuple(sorted(b)) for b in cm["bonds"])
    row["graph"] = cm["z"] == rd_z and list(cm["charge"]) == rd_q and cm_b == rd_b
    if not row["graph"]:
        row["status"] = "graph_differs"
        return row

    AllChem.ComputeGasteigerCharges(rdh)
    rq = [a.GetDoubleProp("_GasteigerCharge") for a in rdh.GetAtoms()]
    cq = [float("nan") if x is None else x for x in cm["gasteiger"]]
    finite = all(map(math.isfinite, rq)) and all(map(math.isfinite, cq))
    row["gasteiger_max_abs"] = max((abs(a - b) for a, b in zip(rq, cq)), default=0.0) if finite else None
    row["gasteiger_nonfinite_same"] = (not finite) and [math.isfinite(x) for x in rq] == [
        math.isfinite(x) for x in cq
    ]

    t = time.perf_counter()
    try:
        rd_ok = AllChem.EmbedMolecule(rdh, randomSeed=seed) == 0
    except RuntimeError as exc:  # RDKit raises for e.g. impossible bounds
        rd_ok = False
        row["rdkit_embed_error"] = str(exc).splitlines()[0][:200]
    row["rdkit_embed_s"] = round(time.perf_counter() - t, 4)
    row["chematic_embed_s"] = round(cm["embed_s"], 4)
    cx = cm.get("coords")
    if cx is None:
        row["chematic_embed_error"] = cm.get("embed_error")
    row["embed"] = {(True, True): "both", (True, False): "rdkit_only", (False, True): "chematic_only"}.get(
        (rd_ok, cx is not None), "neither"
    )
    if rd_ok and cx is not None:
        rx = rdh.GetConformer().GetPositions().tolist()
        row["coord_max_abs"] = max(abs(p - q) for a, b in zip(rx, cx) for p, q in zip(a, b))
        heavy = [i for i, z in enumerate(rd_z) if z != 1]
        row["heavy_rmsd"] = round(kabsch_rmsd([rx[i] for i in heavy], [cx[i] for i in heavy]), 4)
    if cx is not None:
        # Stereo the input leaves unspecified is resolved by the embedding;
        # only what the input specifies must survive. An element that RDKit
        # also fails to perceive from its own embedding (for example a
        # bridgehead nitrogen, whose label 3D perception does not assign)
        # is a limit of the check, not a chematic difference.
        want = specified_stereo(rd)
        lost = lost_stereo(rdh, cx, want)
        row["stereo_specified"] = len(want)
        if want:
            rd_lost = lost_stereo(rdh, rdh.GetConformer().GetPositions().tolist(), want) if rd_ok else []
            row["stereo"] = not [k for k in lost if k not in rd_lost]
            if lost:
                row["stereo_lost"] = lost
                row["stereo_lost_by_rdkit_too"] = [k for k in lost if k in rd_lost]
        else:
            row["stereo"] = None
    row["status"] = "compared"
    return row


def specified_stereo(mol, keys=None) -> dict:
    """CIP labels of assigned centres and E/Z of assigned double bonds."""
    out: dict = {}
    for idx, label in Chem.FindMolChiralCenters(mol, includeUnassigned=False, useLegacyImplementation=True):
        out[("atom", idx)] = label
    for b in mol.GetBonds():
        st = b.GetStereo()
        if st in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            out[("bond", b.GetBeginAtomIdx(), b.GetEndAtomIdx())] = str(st)
    if keys is not None:
        out = {k: v for k, v in out.items() if k in keys}
    return out


def lost_stereo(rdh, coords, want: dict) -> list[str]:
    """Input-specified stereo elements RDKit perceives differently from `coords`."""
    probe = Chem.Mol(rdh)
    probe.RemoveAllConformers()
    conf = Chem.Conformer(probe.GetNumAtoms())
    for i, p in enumerate(coords):
        conf.SetAtomPosition(i, p)
    conf.Set3D(True)
    probe.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(probe)
    got = specified_stereo(probe, keys=want)
    return sorted(str(k) for k in want if got.get(k) != want[k])


def median(xs: list[float]) -> float:
    xs = sorted(xs)
    return xs[len(xs) // 2] if xs else 0.0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--smiles", type=Path, required=True, help="SMILES file: SMILES [name] per line")
    ap.add_argument("--chematic-bin", type=Path, help="ligand_prep_dump example binary (Rust path)")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--charge-tol", type=float, default=1e-9)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    inputs = read_smiles(args.smiles, args.limit)
    if args.chematic_bin:
        stages = binary_stages(args.chematic_bin, [s for s, _ in inputs], args.seed)
        engine = f"rust example {args.chematic_bin.name}"
        version = None
    else:
        import chematic

        stages = [wheel_stage(s, args.seed) for s, _ in inputs]
        engine = "python wheel"
        version = chematic.__version__

    rows = []
    for (smi, name), cm in zip(inputs, stages):
        r = compare(smi, cm, args.seed)
        r["name"] = name
        rows.append(r)

    cmp = [r for r in rows if r["status"] == "compared"]
    gq = [r["gasteiger_max_abs"] for r in cmp if r.get("gasteiger_max_abs") is not None]
    both = [r for r in cmp if r["embed"] == "both"]
    exact = [r for r in both if r["coord_max_abs"] < 1e-3]
    fails = {
        "graph": [r["name"] for r in rows if r["status"] == "graph_differs"],
        "parse": [r["name"] for r in cmp if r.get("parse") is False],
        "gasteiger": [
            r["name"]
            for r in cmp
            if (r["gasteiger_max_abs"] is not None and r["gasteiger_max_abs"] > args.charge_tol)
            or (r["gasteiger_max_abs"] is None and not r["gasteiger_nonfinite_same"])
        ],
        "stereo": [r["name"] for r in cmp if r.get("stereo") is False],
        "chematic_rejects": [r["name"] for r in rows if r["status"] == "chematic_rejects"],
        "embed_rdkit_only": [r["name"] for r in cmp if r["embed"] == "rdkit_only"],
    }
    summary = {
        "inputs": len(rows),
        "rdkit_rejects": sum(r["status"] == "rdkit_rejects" for r in rows),
        "chematic_rejects": len(fails["chematic_rejects"]),
        "compared": len(cmp),
        "graph_identical": len(cmp),
        "parse_identical": sum(1 for r in cmp if r.get("parse") is True),
        "gasteiger_compared_finite": len(gq),
        "gasteiger_nonfinite_in_both": sum(1 for r in cmp if r.get("gasteiger_nonfinite_same")),
        "gasteiger_max_abs": max(gq, default=0.0),
        "embed": {k: sum(1 for r in cmp if r["embed"] == k) for k in ("both", "rdkit_only", "chematic_only", "neither")},
        "embed_coords_identical": len(exact),
        "embed_heavy_rmsd_median_when_different": median([r["heavy_rmsd"] for r in both if r not in exact]),
        "stereo_checked": sum(1 for r in cmp if r.get("stereo") is not None),
        "stereo_preserved": sum(1 for r in cmp if r.get("stereo") is True and "stereo_lost" not in r),
        "stereo_unperceived_for_both": sum(1 for r in cmp if r.get("stereo_lost_by_rdkit_too")),
        "inputs_with_undefined_stereo": sum(1 for r in cmp if r["undefined_stereo"] > 0),
        "chematic_embed_s_total": round(sum(r["chematic_embed_s"] for r in cmp), 2),
        "rdkit_embed_s_total": round(sum(r["rdkit_embed_s"] for r in cmp), 2),
        "failures": fails,
    }
    meta = {
        "engine": engine,
        "chematic": version,
        "rdkit": rdkit.__version__,
        "python": platform.python_version(),
        "platform": f"{platform.system()} {platform.machine()}",
        "input": str(args.smiles),
        "limit": args.limit,
        "seed": args.seed,
        "charge_tol": args.charge_tol,
    }
    args.output.write_text(json.dumps({"meta": meta, "summary": summary, "rows": rows}, indent=1) + "\n")
    print(json.dumps({"meta": meta, "summary": summary}, indent=1))
    return 1 if any(fails[k] for k in ("graph", "parse", "gasteiger", "stereo")) else 0


if __name__ == "__main__":
    sys.exit(main())
