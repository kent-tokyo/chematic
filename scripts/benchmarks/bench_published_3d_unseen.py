#!/usr/bin/env python3
"""Exploratory 3D ensemble comparison for published wheels.

Two sets; independent holdout status has not been established:

* ``reference``: ligands with 3D coordinates shipped in RDKit's
  ``Docs/Book/data`` (``cdk2.sdf``, ``bzr.sdf``). Their coordinates are
  the reference pose for coverage and for constrained embedding.
* ``macro_flex``: rows of ``rdkit-js-browser-candidates-v1.smi`` that are
  neither in ``rdkit-js-browser-10k-v1.smi`` (the 3D lanes sample that file)
  nor in ``3d-categories-v1.tsv``: every macrocycle (largest ring >= 12)
  and a seeded sample of flexible molecules (>= 10 rotatable bonds).

Per molecule and arm, in a fresh process with a deadline:

1. ETKDGv3 ensemble of ``--confs`` conformers (seed 42, one thread);
2. MMFF94 optimization of each conformer (200 iterations), UFF when MMFF94
   cannot type the molecule, and separately UFF on the same embedded
   conformers;
3. the same ensemble with ``pruneRmsThresh`` 0.5 (the toolkit's own pruning);
4. ``reference`` set only: ``ConstrainedEmbed`` on the Bemis-Murcko core's
   reference coordinates.

Everything is scored afterwards with one RDKit build so both arms share the
checker: embedding failures, MMFF/UFF non-convergence, declared stereo
inverted after MMFF, mean pairwise heavy-atom RMS (diversity), best
symmetric heavy-atom RMS to the reference pose (coverage) and core RMS of the
constrained embedding against the reference core coordinates without
realignment.

Usage::

    python scripts/benchmarks/bench_published_3d_unseen.py \
        --rdkit-book-data $RDKIT_SRC/Docs/Book/data \
        --arm chematic-1.2.10=$ENVS/chematic-1.2.10 --arm rdkit=$ENVS/rdkit-2026.9.3 \
        --output 3d-unseen.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import random
import statistics
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
SEED = 42
ITERS = 200
PRUNE = 0.5
FLEX_SAMPLE = 40


# ------------------------------------------------------------------ worker


def worker(kind: str, job: dict) -> dict:
    smiles, confs = job["smiles"], job["confs"]
    out: dict = {}
    if kind == "rdkit":
        import rdkit
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem

        RDLogger.DisableLog("rdApp.*")
        out["version"] = rdkit.__version__
        mh = Chem.AddHs(Chem.MolFromSmiles(smiles))

        def params(prune: float = 0.0):
            p = AllChem.ETKDGv3()
            p.randomSeed = SEED
            p.numThreads = 1
            p.pruneRmsThresh = prune
            return p

        t = time.perf_counter_ns()
        ids = list(AllChem.EmbedMultipleConfs(mh, confs, params()))
        out["embed_ns"] = time.perf_counter_ns() - t
        embedded = [
            [list(mh.GetConformer(i).GetAtomPosition(a)) for a in range(mh.GetNumAtoms())]
            for i in ids
        ]
        out["embedded"] = embedded
        if not embedded:
            return out
        t = time.perf_counter_ns()
        if AllChem.MMFFHasAllMoleculeParams(mh):
            res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=ITERS, numThreads=1)
            out["ff"] = "MMFF94"
        else:
            res = AllChem.UFFOptimizeMoleculeConfs(mh, maxIters=ITERS, numThreads=1)
            out["ff"] = "UFF"
        out["opt_ns"] = time.perf_counter_ns() - t
        out["opt_status"] = [s for s, _ in res]
        out["opt_energy"] = [e for _, e in res]
        out["optimized"] = [
            [list(mh.GetConformer(i).GetAtomPosition(a)) for a in range(mh.GetNumAtoms())]
            for i in ids
        ]
        uff = Chem.Mol(mh)
        for i, coords in zip(ids, embedded):
            conf = uff.GetConformer(i)
            for a, p in enumerate(coords):
                conf.SetAtomPosition(a, p)
        t = time.perf_counter_ns()
        res = AllChem.UFFOptimizeMoleculeConfs(uff, maxIters=ITERS, numThreads=1)
        out["uff_ns"] = time.perf_counter_ns() - t
        out["uff_status"] = [s for s, _ in res]
        pruned = Chem.AddHs(Chem.MolFromSmiles(smiles))
        t = time.perf_counter_ns()
        out["pruned_kept"] = len(AllChem.EmbedMultipleConfs(pruned, confs, params(PRUNE)))
        out["prune_ns"] = time.perf_counter_ns() - t
        if job.get("core_block"):
            core = Chem.MolFromMolBlock(job["core_block"])
            target = Chem.AddHs(Chem.MolFromSmiles(smiles))
            t = time.perf_counter_ns()
            try:
                AllChem.ConstrainedEmbed(target, core)
                out["constrained"] = {
                    "coords": [
                        list(target.GetConformer().GetAtomPosition(a))
                        for a in range(target.GetNumAtoms())
                    ],
                    "rms": float(target.GetProp("EmbedRMS")),
                }
            except ValueError as error:
                out["constrained"] = {"error": str(error)[:200]}
            out["constrained_ns"] = time.perf_counter_ns() - t
        return out

    import chematic as lib

    out["version"] = lib.__version__
    mh = lib.from_smiles(smiles).add_hydrogens()
    t = time.perf_counter_ns()
    embedded = mh.rdkit_embed_multiple_confs(confs, random_seed=SEED)
    out["embed_ns"] = time.perf_counter_ns() - t
    out["embedded"] = [list(map(list, c)) for c in embedded]
    if not embedded:
        return out
    t = time.perf_counter_ns()
    res, out["ff"] = [], "MMFF94"
    for coords in embedded:
        try:
            res.append(mh.rdkit_mmff_optimize(coords, max_iters=ITERS))
        except ValueError:
            out["ff"] = "UFF"
            res = [mh.rdkit_uff_optimize(c, max_iters=ITERS) for c in embedded]
            break
    out["opt_ns"] = time.perf_counter_ns() - t
    out["opt_status"] = [s for s, _, _ in res]
    out["opt_energy"] = [e for _, e, _ in res]
    out["optimized"] = [list(map(list, c)) for _, _, c in res]
    t = time.perf_counter_ns()
    res = [mh.rdkit_uff_optimize(c, max_iters=ITERS) for c in embedded]
    out["uff_ns"] = time.perf_counter_ns() - t
    out["uff_status"] = [s for s, _, _ in res]
    t = time.perf_counter_ns()
    out["pruned_kept"] = len(
        mh.rdkit_embed_multiple_confs(confs, random_seed=SEED, prune_rms_thresh=PRUNE)
    )
    out["prune_ns"] = time.perf_counter_ns() - t
    if job.get("core"):
        cm = {int(k): tuple(v) for k, v in job["core"].items()}
        t = time.perf_counter_ns()
        try:
            coords, rms = mh.rdkit_constrained_embed(cm)
            out["constrained"] = {"coords": list(map(list, coords)), "rms": rms}
        except ValueError as error:
            out["constrained"] = {"error": str(error)[:200]}
        out["constrained_ns"] = time.perf_counter_ns() - t
    return out


# ------------------------------------------------------------------ corpus


def load_sets(book: Path) -> list[dict]:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem.Scaffolds import MurckoScaffold

    RDLogger.DisableLog("rdApp.*")
    rows = []
    for name in ("cdk2.sdf", "bzr.sdf"):
        for i, ref in enumerate(Chem.SDMolSupplier(str(book / name), removeHs=False)):
            if ref is None:
                continue
            ref = Chem.RemoveHs(ref)
            Chem.AssignStereochemistryFrom3D(ref)
            smiles = Chem.MolToSmiles(ref)
            mh = Chem.AddHs(Chem.MolFromSmiles(smiles))
            core = MurckoScaffold.GetScaffoldForMol(ref)
            core_map, core_block = None, None
            if core.GetNumAtoms() >= 3:
                ref_match = ref.GetSubstructMatch(core)
                mh_match = mh.GetSubstructMatch(core)
                if ref_match and mh_match:
                    pos = ref.GetConformer()
                    core_map = {
                        str(m): list(pos.GetAtomPosition(r))
                        for r, m in zip(ref_match, mh_match)
                    }
                    core_block = Chem.MolToMolBlock(core)
            rows.append(
                {
                    "set": "reference",
                    "source": f"{name}#{i}",
                    "smiles": smiles,
                    "reference": Chem.MolToMolBlock(ref),
                    "core": core_map,
                    "core_block": core_block,
                }
            )
    corpora = REPO / "validation" / "benchmark_corpora"
    seen = {
        line.split()[0]
        for line in (corpora / "rdkit-js-browser-10k-v1.smi").read_text().splitlines()
        if line.strip()
    }
    seen |= {
        line.split("\t")[2]
        for line in (corpora / "3d-categories-v1.tsv").read_text().splitlines()
        if line.count("\t") >= 2
    }
    macro, flex = [], []
    for line in (corpora / "rdkit-js-browser-candidates-v1.smi").read_text().splitlines():
        if not line.strip() or line.split()[0] in seen:
            continue
        smiles = line.split()[0]
        m = Chem.MolFromSmiles(smiles)
        if m is None or len(Chem.GetMolFrags(m)) > 1:
            continue
        largest = max((len(r) for r in m.GetRingInfo().AtomRings()), default=0)
        if largest >= 12:
            macro.append(smiles)
        elif rdMolDescriptors.CalcNumRotatableBonds(m) >= 10 and m.GetNumHeavyAtoms() <= 60:
            flex.append(smiles)
    flex = random.Random(SEED).sample(flex, min(FLEX_SAMPLE, len(flex)))
    rows += [{"set": "macro_flex", "source": "macrocycle", "smiles": s} for s in macro]
    rows += [{"set": "macro_flex", "source": "flexible", "smiles": s} for s in flex]
    return rows


# ------------------------------------------------------------------ scoring


def stereo_violations(mol, conformers):
    """Declared CIP labels and E/Z that each conformer's 3D geometry contradicts.

    Same check as ``platinum_development_probe.stereo_violations``, copied so
    the scorer needs only RDKit.
    """
    from rdkit import Chem

    expected = Chem.Mol(mol)
    Chem.AssignStereochemistry(expected, cleanIt=True, force=True)
    atoms = {a.GetIdx(): a.GetProp("_CIPCode") for a in expected.GetAtoms()
             if a.HasProp("_CIPCode")}
    bonds = {b.GetIdx(): str(b.GetStereo()) for b in expected.GetBonds()
             if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
    violations = []
    for coords in conformers:
        probe = Chem.Mol(mol)
        probe.RemoveAllConformers()
        conf = Chem.Conformer(probe.GetNumAtoms())
        for index, point in enumerate(coords):
            conf.SetAtomPosition(index, point)
        probe.AddConformer(conf)
        Chem.AssignStereochemistryFrom3D(probe)
        Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
        bad_atoms = [i for i, code in atoms.items()
                     if probe.GetAtomWithIdx(i).GetPropsAsDict().get("_CIPCode") != code]
        bad_bonds = [i for i, code in bonds.items()
                     if str(probe.GetBondWithIdx(i).GetStereo()) != code]
        violations.append({"atoms": bad_atoms, "bonds": bad_bonds})
    return violations


def score(row: dict, arm: dict) -> dict:
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign

    mh = Chem.AddHs(Chem.MolFromSmiles(row["smiles"]))
    s = {
        "conformers": len(arm["embedded"]),
        "ff": arm["ff"],
        "opt_not_converged": sum(1 for x in arm["opt_status"] if x != 0),
        "uff_not_converged": sum(1 for x in arm["uff_status"] if x != 0),
        "pruned_kept": arm["pruned_kept"],
    }
    opt = arm["optimized"]
    if opt:
        v = stereo_violations(mh, opt)
        s["stereo_inverted_conformers"] = sum(1 for x in v if x["atoms"] or x["bonds"])

    def as_mol(coords_list):
        m = Chem.Mol(mh)
        m.RemoveAllConformers()
        for coords in coords_list:
            c = Chem.Conformer(m.GetNumAtoms())
            for a, p in enumerate(coords):
                c.SetAtomPosition(a, p)
            m.AddConformer(c, assignId=True)
        return m

    # Score both arms with the same RDKit MMFF94 implementation. Only compare
    # converged conformers within the same molecule; optimizer flags come from
    # each arm and do not independently establish stationary points.
    if opt and arm["ff"] == "MMFF94":
        from rdkit.Chem import AllChem
        scored = as_mol(opt)
        props = AllChem.MMFFGetMoleculeProperties(scored, mmffVariant="MMFF94")
        if props is not None:
            energies = []
            for idx, status in enumerate(arm["opt_status"]):
                if status == 0:
                    ff = AllChem.MMFFGetMoleculeForceField(scored, props, confId=idx)
                    energy = ff.CalcEnergy()
                    if not math.isfinite(energy):
                        raise ValueError("non-finite RDKit MMFF energy")
                    energies.append(energy)
            if energies:
                s["rdkit_mmff94_converged_min_kcal_mol"] = min(energies)
                s["converged_energy_conformers"] = len(energies)

    if len(opt) >= 2:
        m = Chem.RemoveHs(as_mol(opt))
        ids = [c.GetId() for c in m.GetConformers()]
        rms = []
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                rms.append(rdMolAlign.AlignMol(Chem.Mol(m, confId=ids[i]), m, refCid=ids[j]))
        s["mean_pairwise_rms"] = statistics.fmean(rms)
    if row.get("reference") and opt:
        ref = Chem.MolFromMolBlock(row["reference"])
        m = Chem.RemoveHs(as_mol(opt))
        s["best_rms_to_reference"] = min(
            rdMolAlign.GetBestRMS(m, ref, prbId=c.GetId()) for c in m.GetConformers()
        )
    if row.get("core"):
        c = arm.get("constrained", {})
        if "coords" in c:
            core = Chem.MolFromMolBlock(row["core_block"])
            target = [list(core.GetConformer().GetAtomPosition(k)) for k in range(core.GetNumAtoms())]
            best = None
            for match in mh.GetSubstructMatches(core, uniquify=False, maxMatches=10000):
                d2 = [
                    sum((c["coords"][a][k] - target[i][k]) ** 2 for k in range(3))
                    for i, a in enumerate(match)
                ]
                r = (sum(d2) / len(d2)) ** 0.5
                best = r if best is None else min(best, r)
            s["constrained_core_rms"] = best
            s["constrained_embed_rms"] = c["rms"]
        else:
            s["constrained_error"] = c.get("error")
    return s


# ------------------------------------------------------------------ driver


def run(kind: str, path: str, job_file: Path, timeout: float) -> dict:
    env = os.environ.copy()
    env["PYTHONPATH"] = path
    env["RAYON_NUM_THREADS"] = "1"  # one thread for both arms
    t = time.perf_counter()
    try:
        p = subprocess.run(
            [sys.executable, "-s", __file__, "--worker", kind, "--job", str(job_file)],
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return {"outcome": "timeout", "wall_s": time.perf_counter() - t}
    if p.returncode:
        return {"outcome": "error", "error": (p.stderr.strip().splitlines() or [""])[-1][:300]}
    out = json.loads(p.stdout)
    out["outcome"] = "ok" if out["embedded"] else "embedding_failed"
    out["wall_s"] = time.perf_counter() - t
    return out


def dist(values):
    values = sorted(values)
    if not values:
        return None
    q = lambda p: values[min(len(values) - 1, int(p * (len(values) - 1) + 0.5))]
    return {"n": len(values), "median": statistics.median(values), "p90": q(0.9), "max": values[-1]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--worker")
    ap.add_argument("--job", type=Path)
    ap.add_argument("--rdkit-book-data", type=Path)
    ap.add_argument("--arm", action="append", default=[], help="name=site-packages path")
    ap.add_argument("--confs", type=int, default=10)
    ap.add_argument("--timeout", type=float, default=300)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--set", choices=("reference", "macro_flex"), help="run one set only")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.worker:
        print(json.dumps(worker(args.worker, json.loads(args.job.read_text()))))
        return

    rows = [r for r in load_sets(args.rdkit_book_data) if args.set in (None, r["set"])]
    rows = rows[: args.limit]
    arms = [a.split("=", 1) for a in args.arm]
    job_file = args.output.with_suffix(".job.json")
    results = []
    for n, row in enumerate(rows):
        job_file.write_text(json.dumps({"smiles": row["smiles"], "confs": args.confs,
                                        "core": row.get("core"),
                                        "core_block": row.get("core_block")}))
        entry = {k: row[k] for k in ("set", "source", "smiles")}
        order = arms if n % 2 == 0 else arms[::-1]
        for name, path in order:
            kind = "rdkit" if name.startswith("rdkit") else "chematic"
            out = run(kind, path, job_file, args.timeout)
            res = {k: out[k] for k in out if k.endswith("_ns") or k in ("outcome", "error",
                                                                          "version", "wall_s")}
            if out["outcome"] == "ok":
                res.update(score(row, out))
            entry[name] = res
        results.append(entry)
        if (n + 1) % 20 == 0:
            print(f"{n + 1}/{len(rows)}", flush=True)
    job_file.unlink(missing_ok=True)

    summary = {}
    for subset in ("reference", "macro_flex"):
        part = [r for r in results if r["set"] == subset]
        if not part:
            continue
        for name, _ in arms:
            ok = [r[name] for r in part if r[name]["outcome"] == "ok"]
            s = {
                "molecules": len(part),
                "outcomes": {o: sum(1 for r in part if r[name]["outcome"] == o)
                             for o in {r[name]["outcome"] for r in part}},
                "short_ensembles": sum(1 for x in ok if x["conformers"] < args.confs),
                "conformers": sum(x["conformers"] for x in ok),
                "uff_fallback_molecules": sum(1 for x in ok if x["ff"] == "UFF"),
                "opt_not_converged": sum(x["opt_not_converged"] for x in ok),
                "uff_not_converged": sum(x["uff_not_converged"] for x in ok),
                "stereo_inverted_conformers": sum(x.get("stereo_inverted_conformers", 0)
                                                  for x in ok),
                "pruned_kept": sum(x["pruned_kept"] for x in ok),
                "mean_pairwise_rms": dist([x["mean_pairwise_rms"] for x in ok
                                           if "mean_pairwise_rms" in x]),
                "best_rms_to_reference": dist([x["best_rms_to_reference"] for x in ok
                                               if "best_rms_to_reference" in x]),
                "constrained_core_rms": dist([x["constrained_core_rms"] for x in ok
                                              if "constrained_core_rms" in x]),
                "constrained_errors": sum(1 for x in ok if "constrained_error" in x),
            }
            for key in ("embed_ns", "opt_ns", "uff_ns", "prune_ns", "constrained_ns"):
                vals = [x[key] / 1e6 for x in ok if key in x]
                if vals:
                    s[key.replace("_ns", "_ms")] = dist(vals)
            summary[f"{subset}/{name}"] = s
    report = {
        "schema": "published-3d-exploratory/v2",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "host": {"platform": platform.platform(), "python": sys.version.split()[0],
                 "cpus": os.cpu_count()},
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "inputs": {
            name: hashlib.sha256((args.rdkit_book_data / name).read_bytes()).hexdigest()
            for name in ("cdk2.sdf", "bzr.sdf")
        },
        "settings": {"confs": args.confs, "seed": SEED, "max_iters": ITERS,
                     "prune_rms_thresh": PRUNE, "timeout_s": args.timeout},
        "arms": [a for a, _ in arms],
        "summary": summary,
        "rows": results,
    }
    args.output.write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main()
