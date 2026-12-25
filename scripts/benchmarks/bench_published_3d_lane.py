#!/usr/bin/env python3
"""One-conformer ETKDG/MMFF lane for published wheels with explicit outcomes.

Each (molecule, arm) runs in a fresh process with a hard wall deadline, so a
slow arm is recorded as ``timeout`` rather than dropped. Every row keeps one
of these outcomes: ``ok``, ``embedding_failed``, ``error`` (raised or
refused), ``timeout``, ``worker_exit`` or ``atom_order_mismatch``. Geometry
and stereo are scored afterwards with one RDKit build so all arms share the
same checker; declared stereo is classified as satisfied, violated or
unevaluable (no coordinates). This is an equal-call lane, not proof that the
toolkits perform identical internal work.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

DEFAULT_ARMS = ("chematic-1.2.4", "chematic-1.2.5", "chematic-1.2.6", "rdkit", "cosmolkit")
# ``chematic-<v>-fallback`` arms call the coordinate-returning fallback API
# (>= 1.2.6) of the ``chematic-<v>`` install; they reuse that arm's path.
KNOWN_ARMS = ("chematic-1.2.4", "chematic-1.2.5", "chematic-1.2.6", "chematic-1.2.7",
              "chematic-1.2.7-fallback", "chematic-1.2.8", "chematic-1.2.8-fallback",
              "chematic-1.2.9", "chematic-1.2.10", "chematic-1.2.10-fallback",
              "chematic-1.2.12", "chematic-1.2.13", "chematic-1.2.13-fallback",
              "chematic-1.3.11", "chematic-1.3.12", "chematic-1.3.12-fallback",
              "chematic-1.3.14", "chematic-1.3.14-fallback",
              "rdkit", "cosmolkit")
ARMS = DEFAULT_ARMS
SEED = 42
MMFF_ITERS = 200


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def worker(engine: str, smiles: str) -> dict:
    start = time.perf_counter_ns()
    if engine == "chematic-fallback":
        import chematic as lib
        mol = lib.from_smiles(smiles).add_hydrogens()
        prepared = time.perf_counter_ns()
        result = mol.etkdg_embed_multiple_confs_mixed_checked_with_fallback(
            1, random_seed=SEED, max_mmff_iters=MMFF_ITERS)
        done = time.perf_counter_ns()
        if not result:
            return {"outcome": "embedding_failed", "version": lib.__version__,
                    "embed_ns": done - prepared}
        status, energy, coords, reason = result[0]
        elements = [a[1] for a in mol.atom_table]
        bonds = sorted([min(a, b), max(a, b)] for a, b, _order, _ in mol.bond_table)
        return {"outcome": "ok", "version": lib.__version__, "embed_ns": done - prepared,
                "mmff_status": status, "energy": energy, "coordinates": coords,
                "mmff_unavailable_reason": reason, "elements": elements, "bonds": bonds}
    if engine == "chematic":
        import chematic as lib
        mol = lib.from_smiles(smiles).add_hydrogens()
        prepared = time.perf_counter_ns()
        result = mol.etkdg_embed_multiple_confs_mmff_corrected(
            1, random_seed=SEED, max_mmff_iters=MMFF_ITERS)
        done = time.perf_counter_ns()
        if not result:
            return {"outcome": "embedding_failed", "version": lib.__version__,
                    "embed_ns": done - prepared}
        status, energy, coords = result[0][0], result[0][1], result[0][2]
        if not math.isfinite(energy):
            # 1.2.8+: MMFF94 unavailable -> status -1 embedded coordinates, NaN energy.
            energy = None
        elements = [a[1] for a in mol.atom_table]
        # Connectivity only: bond-order spelling (Kekule vs aromatic) differs by toolkit.
        bonds = sorted([min(a, b), max(a, b)] for a, b, _order, _ in mol.bond_table)
        return {"outcome": "ok", "version": lib.__version__, "embed_ns": done - prepared,
                "mmff_status": status, "energy": energy, "coordinates": coords,
                "elements": elements, "bonds": bonds}
    if engine == "rdkit":
        import rdkit as lib
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
        RDLogger.DisableLog("rdApp.*")
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        prepared = time.perf_counter_ns()
        params = AllChem.ETKDGv3()
        params.randomSeed = SEED
        params.numThreads = 1
        if AllChem.EmbedMolecule(mol, params) != 0:
            return {"outcome": "embedding_failed", "version": lib.__version__,
                    "embed_ns": time.perf_counter_ns() - prepared}
        status = AllChem.MMFFOptimizeMolecule(mol, maxIters=MMFF_ITERS)
        done = time.perf_counter_ns()
        coords = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        return {"outcome": "ok", "version": lib.__version__, "embed_ns": done - prepared,
                "mmff_status": status, "coordinates": coords}
    import cosmolkit as lib
    mol = lib.Molecule.from_smiles(smiles).with_hydrogens()
    prepared = time.perf_counter_ns()
    embedded = mol.with_3d_conformer(random_seed=SEED, num_threads=1)
    optimized = embedded.with_mmff_optimized_conformers(num_threads=1, max_iterations=MMFF_ITERS)
    done = time.perf_counter_ns()
    block = optimized.molecule.to_sdf_3d()
    block = block() if callable(block) else block
    outcome = optimized.conformer_results[0]
    return {"outcome": "ok", "version": lib.__version__, "embed_ns": done - prepared,
            "mmff_status": outcome.status_code, "molblock": block}


def run_one(arm: str, path: Path | None, smiles: str, seconds: float) -> dict:
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    if path is not None:
        env["PYTHONPATH"] = str(path)
    if arm.startswith("chematic"):
        engine = "chematic-fallback" if arm.endswith("-fallback") else "chematic"
    else:
        engine = arm
    cmd = [sys.executable, __file__, "--worker", engine, "--smiles", smiles]
    start = time.perf_counter()
    try:
        process = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=seconds)
    except subprocess.TimeoutExpired:
        return {"outcome": "timeout", "wall_s": time.perf_counter() - start}
    wall = time.perf_counter() - start
    if process.returncode:
        tail = process.stderr.strip().splitlines()[-1:] or ["no stderr"]
        return {"outcome": "error", "error": tail[0][:300], "wall_s": wall}
    try:
        result = json.loads(process.stdout)
    except json.JSONDecodeError:
        return {"outcome": "worker_exit", "wall_s": wall}
    result["wall_s"] = wall
    return result


def worker_main(engine: str, smiles: str) -> None:
    try:
        print(json.dumps(worker(engine, smiles), allow_nan=False))
    except Exception as error:  # refusals and failures stay visible
        print(f"{type(error).__name__}: {error}", file=sys.stderr)
        sys.exit(3)


def score(row: dict, smiles: str) -> None:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    from platinum_development_probe import stereo_violations
    from platinum_geometry import check_geometry, prepare_geometry_checks

    reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
    checks = prepare_geometry_checks(reference)
    expected = Chem.Mol(reference)
    Chem.AssignStereochemistry(expected, cleanIt=True, force=True)
    declared = (sum(a.HasProp("_CIPCode") for a in expected.GetAtoms())
                + sum(b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
                      for b in expected.GetBonds()))
    row["declared_stereo"] = declared
    ref_bonds = sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                        max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] for b in reference.GetBonds())
    for arm in ARMS:
        result = row[arm]
        if result["outcome"] != "ok":
            result["stereo"] = "unevaluable" if declared else "none_declared"
            continue
        coords = result.pop("coordinates", None)
        if "molblock" in result:
            probe = Chem.MolFromMolBlock(result.pop("molblock"), removeHs=False, sanitize=False)
            match = probe is not None and probe.GetNumAtoms() == reference.GetNumAtoms() and all(
                a.GetAtomicNum() == b.GetAtomicNum()
                for a, b in zip(probe.GetAtoms(), reference.GetAtoms())) and sorted(
                [min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())]
                for b in probe.GetBonds()) == ref_bonds
            coords = ([list(probe.GetConformer().GetAtomPosition(i)) for i in range(probe.GetNumAtoms())]
                      if match else None)
        elif "elements" in result:
            match = (result.pop("elements") == [a.GetAtomicNum() for a in reference.GetAtoms()]
                     and result.pop("bonds") == ref_bonds)
        else:
            match = True
        if not match or coords is None:
            result["outcome"] = "atom_order_mismatch"
            result["stereo"] = "unevaluable" if declared else "none_declared"
            continue
        result["geometry"] = check_geometry(coords, checks)
        if declared:
            violations = stereo_violations(reference, [coords])[0]
            bad = len(violations["atoms"]) + len(violations["bonds"])
            result["stereo"] = "violated" if bad else "satisfied"
        else:
            result["stereo"] = "none_declared"
        result["mmff_converged"] = result.get("mmff_status") == 0


def summarize(rows: list[dict]) -> dict:
    summary = {}
    for arm in ARMS:
        results = [r[arm] for r in rows]
        outcomes, stereo = {}, {}
        for r in results:
            outcomes[r["outcome"]] = outcomes.get(r["outcome"], 0) + 1
            stereo[r["stereo"]] = stereo.get(r["stereo"], 0) + 1
        ok = [r for r in results if r["outcome"] == "ok"]
        times = sorted(r["embed_ns"] / 1e6 for r in ok)

        def q(p):
            return times[min(len(times) - 1, int(p * (len(times) - 1) + 0.5))] if times else None

        sound = sum(1 for r in ok if r["geometry"].get("finite", True)
                    and r["geometry"].get("bond_violations", 0) == 0
                    and r["geometry"].get("angle_violations", 0) == 0
                    and r["geometry"].get("heavy_atom_clashes", 0) == 0)
        summary[arm] = {
            "version": next((r["version"] for r in results if "version" in r), None),
            "outcomes": outcomes, "stereo": stereo,
            "mmff_converged": sum(1 for r in ok if r.get("mmff_converged")),
            "geometry_sound": sound,
            "embed_plus_mmff_ms": {"n": len(times), "p10": q(0.10), "median": q(0.5),
                                   "p90": q(0.90), "p99": q(0.99),
                                   "max": times[-1] if times else None,
                                   "mean": statistics.fmean(times) if times else None},
        }
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", choices=("chematic", "chematic-fallback", "rdkit", "cosmolkit"))
    parser.add_argument("--arms", default=",".join(DEFAULT_ARMS),
                        help="comma-separated subset of " + ",".join(KNOWN_ARMS))
    parser.add_argument("--smiles")
    parser.add_argument("--corpus", type=Path)
    parser.add_argument("--first-row", type=int, default=1000)
    parser.add_argument("--sample", type=int, default=200)
    parser.add_argument("--sample-seed", type=int, default=20261128)
    parser.add_argument("--seconds", type=float, default=10.0)
    parser.add_argument("--output", type=Path)
    for arm in KNOWN_ARMS:
        if not arm.endswith("-fallback"):
            parser.add_argument(f"--{arm}-path", type=Path)
    args = parser.parse_args()
    global ARMS
    ARMS = tuple(args.arms.split(","))
    unknown = set(ARMS) - set(KNOWN_ARMS)
    if unknown:
        parser.error(f"unknown arms: {sorted(unknown)}")
    if args.worker:
        worker_main(args.worker, args.smiles)
        return
    if args.corpus is None or args.output is None:
        parser.error("corpus and output are required")
    data = args.corpus.read_bytes()
    rows = [line.split()[0] for line in data.decode().splitlines() if line.strip()]
    pool = rows[args.first_row:]
    selected = random.Random(args.sample_seed).sample(range(len(pool)), args.sample)
    report = {
        "schema": "published-3d-lane/v1",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "host": {"platform": platform.platform(), "python": sys.version, "cpus": os.cpu_count()},
        "corpus": {"path": str(args.corpus), "sha256": sha(data), "first_row": args.first_row,
                   "sample": args.sample, "sample_seed": args.sample_seed},
        "script_sha256": sha(Path(__file__).read_bytes()),
        "protocol": {"seed": SEED, "mmff_max_iters": MMFF_ITERS, "conformers": 1,
                     "deadline_s": args.seconds,
                     "deadline_scope": "per (molecule, arm) fresh process, including interpreter start",
                     "timed": "embed_ns covers embedding plus MMFF after hydrogens are added",
                     "order": "arm order rotates per molecule",
                     "chematic_call": "etkdg_embed_multiple_confs_mmff_corrected(1, random_seed=42, max_mmff_iters=200)",
                     "chematic_fallback_call": "etkdg_embed_multiple_confs_mixed_checked_with_fallback(1, random_seed=42, max_mmff_iters=200)",
                     "rdkit_call": "ETKDGv3 randomSeed=42 numThreads=1; MMFFOptimizeMolecule(maxIters=200)",
                     "cosmolkit_call": "with_3d_conformer(random_seed=42, num_threads=1); with_mmff_optimized_conformers(max_iterations=200)",
                     "scoring": "RDKit 3D CIP/E-Z on all heavy and H coordinates; UFF-reference bond/angle/clash screen"},
        "arms": list(ARMS),
        "load_average_start": list(os.getloadavg()),
        "rows": [],
    }
    for count, index in enumerate(selected):
        smiles = pool[index]
        row = {"row": args.first_row + index, "smiles": smiles}
        order = ARMS[count % len(ARMS):] + ARMS[:count % len(ARMS)]
        for arm in order:
            path_arm = arm.removesuffix("-fallback")
            row[arm] = run_one(arm, getattr(args, f"{path_arm}_path".replace("-", "_")),
                               smiles, args.seconds)
        score(row, smiles)
        report["rows"].append(row)
        print(f"{count + 1}/{len(selected)}", {a: row[a]["outcome"] for a in ARMS}, flush=True)
    report["load_average_end"] = list(os.getloadavg())
    report["summary"] = summarize(report["rows"])
    args.output.write_text(json.dumps(report, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
