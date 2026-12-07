#!/usr/bin/env python3
"""3D slow tail and reference-pose recovery under a time budget, for published wheels.

Answers four questions per toolkit on macrocycles and on bridged, cage and
small-ring molecules:

* how slow is the slow tail (p95 / p99 of the per-conformer and per-molecule
  time, embedding + MMFF94);
* how often does it reach a protein-bound reference pose within a fixed
  wall-clock budget;
* does any returned conformer invert declared stereo;
* how often does MMFF94 (200 iterations, RDKit's default) stop before
  converging.

Sets:

* ``macro_pdb``: a fixed sample of the scaffold-disjoint holdout of the
  MacroCycle Benchmark (dptech-corp, commit ``6afbb010``; see
  ``benchmarks/2026-11-22-macrocycle-pdb-evaluation.md``), one case per
  scaffold, ordered by SHA-256 of the case name. The ligand SDF is the
  reference pose. Pass the directory holding ``<case>.sdf`` files and the
  pinned ``benchmark_index.csv``.
* ``categories``: ``validation/benchmark_corpora/3d-categories-v1.tsv``
  (bridged, cage, small ring, macrocycle, drug reference). No reference pose;
  energies are compared with RDKit's.

Per molecule and arm, in a fresh process (``RAYON_NUM_THREADS=1``,
``numThreads=1``), attempts run one conformer at a time with the seed
schedule ``42 * (attempt + 1)``: ETKDGv3 embedding of one conformer, then
MMFF94 optimization (200 iterations; UFF when MMFF94 cannot type the
molecule). Attempts stop at ``--attempts`` or when the molecule's elapsed
embedding + optimization time passes ``--budget`` seconds. Each attempt is
written as it finishes, so a hard timeout keeps the finished ones.

With ``--prepared-mmff-only``, prepare hydrogenated molecules before the
timer, skip chematic's preflight embedding, copy the prepared COSMolKit
molecule, and reject unsupported MMFF molecules instead of using UFF. The
timer then covers the first embedding and MMFF optimization. The APIs still
perform different copies and initialization; this is not identical code. Use
a different output path for each protocol because partial results are resumed.

Everything is scored afterwards with one RDKit build: declared CIP / E-Z
stereo of each optimized conformer, symmetry-aware heavy-atom RMS to the
reference pose (``GetBestRMS``), RDKit MMFF94 energy of each optimized
conformer. A conformer "recovers" the reference when it keeps declared
stereo and its heavy-atom RMS is at most the threshold.

Usage::

    python scripts/benchmarks/bench_published_3d_tail.py --set macro_pdb \
        --macro-dir /tmp/macro --limit 60 \
        --arm chematic-1.2.12=$ENVS/chematic-1.2.12 \
        --arm rdkit-2026.9.3=$ENVS/rdkit-2026.9.3 \
        --arm cosmolkit-0.6.5=$ENVS/cosmolkit-0.6.5 \
        --scorer $ENVS/rdkit-2026.9.3 --jobs 2 --output tail-macro.json
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
SEED = 42
ITERS = 200
THRESHOLDS = (1.0, 1.5, 2.0)
BUDGETS = (1, 5, 15, 30, 60)


# ------------------------------------------------------------------ worker


def worker(kind: str, job: dict, out_path: Path) -> None:
    smiles, attempts, budget = job["smiles"], job["attempts"], job["budget"]
    prepared_mmff_only = job.get("prepared_mmff_only", False)
    sink = out_path.open("w")

    def emit(record: dict) -> None:
        sink.write(json.dumps(record) + "\n")
        sink.flush()

    if kind == "rdkit":
        import rdkit
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem

        RDLogger.DisableLog("rdApp.*")
        emit({"version": rdkit.__version__})
        mh = Chem.AddHs(Chem.MolFromSmiles(smiles))
        mmff = AllChem.MMFFHasAllMoleculeParams(mh)

        def embed(seed):
            p = AllChem.ETKDGv3()
            p.randomSeed = seed
            p.numThreads = 1
            m = Chem.Mol(mh)
            if AllChem.EmbedMolecule(m, p) != 0:
                return None
            return m

        def optimize(m):
            if mmff:
                status = AllChem.MMFFOptimizeMolecule(m, maxIters=ITERS)
            else:
                status = AllChem.UFFOptimizeMolecule(m, maxIters=ITERS)
            pos = m.GetConformer().GetPositions()
            return status, pos.tolist()

    elif kind == "cosmolkit":
        import cosmolkit

        emit({"version": cosmolkit.version() if callable(getattr(cosmolkit, "version", None))
              else cosmolkit.__version__})
        mh = cosmolkit.Molecule.from_smiles(smiles).with_hydrogens()
        mmff = mh.mmff_has_all_molecule_params()

        def embed(seed):
            p = cosmolkit.EmbedParams.etkdg_v3()
            p.random_seed = seed
            p.num_threads = 1
            m = (mh.copy() if prepared_mmff_only else
                 cosmolkit.Molecule.from_smiles(smiles).with_hydrogens())
            r = m.embed_3d_conformer_result_(p)
            return m if r.ok else None

        def optimize(m):
            r = m.with_mmff_optimized(max_iterations=ITERS) if mmff else \
                m.with_uff_optimized(max_iterations=ITERS)
            return int(r.status_code), [list(map(float, x)) for x in r.molecule.coordinates_3d()]

    else:
        import chematic

        emit({"version": chematic.__version__})
        mh = chematic.from_smiles(smiles).add_hydrogens()
        if prepared_mmff_only:
            mmff = True  # The timed MMFF call reports unsupported molecules.
        else:
            try:
                mh.rdkit_mmff_energy(mh.rdkit_embed(random_seed=1))
                mmff = True
            except (ValueError, RuntimeError):
                mmff = False

        def embed(seed):
            try:
                return mh.rdkit_embed(random_seed=seed)
            except RuntimeError:
                return None

        def optimize(coords):
            if mmff:
                try:
                    status, _, c = mh.rdkit_mmff_optimize(coords, max_iters=ITERS)
                    return status, [list(x) for x in c]
                except ValueError:
                    if prepared_mmff_only:
                        raise
            status, _, c = mh.rdkit_uff_optimize(coords, max_iters=ITERS)
            return status, [list(x) for x in c]

    if prepared_mmff_only and not mmff:
        raise ValueError("prepared-MMFF benchmark requires MMFF parameters")
    emit({"ff": "MMFF94" if mmff else "UFF"})
    elapsed = 0
    for k in range(attempts):
        seed = SEED * (k + 1)
        t = time.perf_counter_ns()
        m = embed(seed)
        embed_ns = time.perf_counter_ns() - t
        if m is None:
            elapsed += embed_ns
            emit({"attempt": k, "seed": seed, "embed_ns": embed_ns, "ok": False})
        else:
            t = time.perf_counter_ns()
            status, coords = optimize(m)
            opt_ns = time.perf_counter_ns() - t
            elapsed += embed_ns + opt_ns
            emit({"attempt": k, "seed": seed, "embed_ns": embed_ns, "opt_ns": opt_ns,
                  "ok": True, "status": int(status), "coords": coords})
        if elapsed > budget * 1e9:
            break
    sink.close()


# ------------------------------------------------------------------ corpus


def load_rows(args) -> list[dict]:
    if args.set == "categories":
        rows = []
        for line in (REPO / "validation/benchmark_corpora/3d-categories-v1.tsv").read_text().splitlines():
            if line.count("\t") >= 2:
                cat, name, smi = line.split("\t")[:3]
                rows.append({"name": name, "category": cat, "smiles": smi})
        return rows[: args.limit]
    from rdkit import Chem

    index = {r["case_id"]: r for r in csv.DictReader((args.macro_dir / "benchmark_index.csv").open())}
    import gzip

    split = json.load(gzip.open(REPO / "validation/results/macrocycle-pdb-scaffold-split-2026-11-22.json.gz"))
    holdout = [r for r in split["rows"] if r["split"] == "holdout"]
    holdout.sort(key=lambda r: hashlib.sha256(r["name"].encode()).hexdigest())
    seen, rows = set(), []
    for r in holdout:
        if r["scaffold_sha256"] in seen:
            continue
        seen.add(r["scaffold_sha256"])
        name = r["name"]
        ref = Chem.MolFromMolFile(str(args.macro_dir / f"{name}.sdf"), removeHs=False)
        smiles = index[name]["unprotonated_isomeric_smiles"]
        ref = Chem.RemoveHs(ref)
        rows.append({
            "name": name,
            "ring_size": int(index[name]["primary_ring_size"]),
            "heavy_atoms": ref.GetNumHeavyAtoms(),
            "smiles": smiles,
            "reference": Chem.MolToMolBlock(ref),
        })
        if args.limit and len(rows) >= args.limit:
            break
    return rows


# ------------------------------------------------------------------ scoring


def stereo_ok(mh, expected_atoms, expected_bonds, coords) -> bool:
    from rdkit import Chem

    probe = Chem.Mol(mh)
    probe.RemoveAllConformers()
    conf = Chem.Conformer(probe.GetNumAtoms())
    for i, p in enumerate(coords):
        conf.SetAtomPosition(i, p)
    probe.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(probe)
    Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
    for i, code in expected_atoms.items():
        if probe.GetAtomWithIdx(i).GetPropsAsDict().get("_CIPCode") != code:
            return False
    for i, code in expected_bonds.items():
        if str(probe.GetBondWithIdx(i).GetStereo()) != code:
            return False
    return True


def score(row: dict, attempts: list[dict]) -> list[dict]:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign

    mh = Chem.AddHs(Chem.MolFromSmiles(row["smiles"]))
    expected = Chem.Mol(mh)
    Chem.AssignStereochemistry(expected, cleanIt=True, force=True)
    atoms = {a.GetIdx(): a.GetProp("_CIPCode") for a in expected.GetAtoms() if a.HasProp("_CIPCode")}
    bonds = {b.GetIdx(): str(b.GetStereo()) for b in expected.GetBonds()
             if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
    ref = Chem.MolFromMolBlock(row["reference"]) if row.get("reference") else None
    props = AllChem.MMFFGetMoleculeProperties(mh) if AllChem.MMFFHasAllMoleculeParams(mh) else None
    out = []
    for a in attempts:
        s = {k: a[k] for k in ("attempt", "embed_ns", "opt_ns", "ok", "status") if k in a}
        if a["ok"]:
            coords = a["coords"]
            s["stereo_ok"] = stereo_ok(mh, atoms, bonds, coords)
            m = Chem.Mol(mh)
            m.RemoveAllConformers()
            conf = Chem.Conformer(m.GetNumAtoms())
            for i, p in enumerate(coords):
                conf.SetAtomPosition(i, p)
            m.AddConformer(conf, assignId=True)
            if props is not None:
                ff = AllChem.MMFFGetMoleculeForceField(m, props)
                s["mmff_energy"] = ff.CalcEnergy()
            if ref is not None:
                s["rms"] = rdMolAlign.GetBestRMS(Chem.RemoveHs(m), ref, maxMatches=20000)
        out.append(s)
    return out


# ------------------------------------------------------------------ driver


def run_one(kind: str, path: str, row: dict, args) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        job = Path(tmp) / "job.json"
        res = Path(tmp) / "out.jsonl"
        job.write_text(json.dumps({"smiles": row["smiles"], "attempts": args.attempts,
                                   "budget": args.budget, "prepared_mmff_only": args.prepared_mmff_only}))
        env = os.environ.copy()
        env["PYTHONPATH"] = path
        env["RAYON_NUM_THREADS"] = "1"
        outcome = "ok"
        t = time.perf_counter()
        try:
            p = subprocess.run([sys.executable, "-s", __file__, "--worker", kind, "--job", str(job),
                                "--worker-out", str(res)], env=env, capture_output=True, text=True,
                               timeout=args.budget + args.grace, check=False)
            if p.returncode:
                outcome = "error: " + ((p.stderr.strip().splitlines() or [""])[-1][:300])
        except subprocess.TimeoutExpired:
            outcome = "timeout"
        wall = time.perf_counter() - t
        lines = [json.loads(x) for x in res.read_text().splitlines()] if res.exists() else []
    meta = {k: v for line in lines if "attempt" not in line for k, v in line.items()}
    attempts = [x for x in lines if "attempt" in x]
    return {"outcome": outcome, "wall_s": wall, "prepared_mmff_only": args.prepared_mmff_only,
            **meta, "attempts": attempts}


def quantiles(values):
    values = sorted(values)
    if not values:
        return None
    q = lambda p: values[min(len(values) - 1, int(p * (len(values) - 1) + 0.5))]
    return {"n": len(values), "median": statistics.median(values), "p90": q(0.9),
            "p95": q(0.95), "p99": q(0.99), "max": values[-1]}


def summarize(rows, results, arm_names, set_name) -> dict:
    summary = {}
    for arm in arm_names:
        per_conf, per_mol, recov = [], [], {t: {b: 0 for b in BUDGETS} for t in THRESHOLDS}
        recov_fixed = {t: 0 for t in THRESHOLDS}
        best_rms = []
        n_conf = n_fail = n_stereo = n_nc = n_none = n_timeout = n_err = 0
        energy_gap = []
        for row in rows:
            r = results[row["name"]].get(arm)
            if r is None:
                continue
            if r["outcome"] == "timeout":
                n_timeout += 1
            elif r["outcome"] != "ok":
                n_err += 1
            elapsed, first = 0.0, {t: None for t in THRESHOLDS}
            ok_any = False
            for a in r["scored"]:
                dt = (a["embed_ns"] + a.get("opt_ns", 0)) / 1e9
                elapsed += dt
                if not a["ok"]:
                    n_fail += 1
                    continue
                ok_any = True
                n_conf += 1
                per_conf.append(dt)
                n_stereo += not a["stereo_ok"]
                n_nc += a["status"] != 0
                for t in THRESHOLDS:
                    if first[t] is None and a["stereo_ok"] and a.get("rms", 1e9) <= t:
                        first[t] = elapsed
            if r["scored"]:
                per_mol.append(elapsed)
            n_none += not ok_any
            rms = [a["rms"] for a in r["scored"] if a["ok"] and a["stereo_ok"] and "rms" in a]
            if rms:
                best_rms.append(min(rms))
            for t in THRESHOLDS:
                if first[t] is not None:
                    recov_fixed[t] += 1
                    for b in BUDGETS:
                        recov[t][b] += first[t] <= b
            ref_arm = results[row["name"]].get(arm_names[0])
            mine = [a["mmff_energy"] for a in r["scored"] if a["ok"] and "mmff_energy" in a]
            if ref_arm:
                theirs = [a["mmff_energy"] for a in ref_arm["scored"] if a["ok"] and "mmff_energy" in a]
                if mine and theirs:
                    energy_gap.append(min(mine) - min(theirs))
        s = {
            "molecules": sum(1 for row in rows if arm in results[row["name"]]),
            "conformers": n_conf, "embedding_failures": n_fail, "no_conformer": n_none,
            "timeouts": n_timeout, "errors": n_err,
            "stereo_inverted_conformers": n_stereo, "mmff_not_converged": n_nc,
            "seconds_per_conformer": quantiles(per_conf),
            "seconds_per_molecule": quantiles(per_mol),
        }
        if set_name == "macro_pdb":
            s["best_rms"] = quantiles(best_rms)
            s["recovered_any_attempt"] = {str(t): recov_fixed[t] for t in THRESHOLDS}
            s["recovered_within_budget"] = {str(t): {str(b): recov[t][b] for b in BUDGETS}
                                            for t in THRESHOLDS}
        else:
            s["lowest_energy_minus_first_arm"] = quantiles(energy_gap)
        summary[arm] = s
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--worker")
    ap.add_argument("--job", type=Path)
    ap.add_argument("--worker-out", type=Path)
    ap.add_argument("--set", choices=("macro_pdb", "categories"), default="macro_pdb")
    ap.add_argument("--macro-dir", type=Path)
    ap.add_argument("--arm", action="append", default=[], help="name=site-packages path; "
                    "name starts with chematic, rdkit or cosmolkit")
    ap.add_argument("--scorer", help="site-packages path of the RDKit used for scoring")
    ap.add_argument("--prepared-mmff-only", action="store_true",
                    help="time embedding and MMFF optimization on prepared molecules; reject UFF")
    ap.add_argument("--attempts", type=int, default=10)
    ap.add_argument("--budget", type=float, default=60.0, help="seconds of embed+optimize per molecule")
    ap.add_argument("--grace", type=float, default=120.0)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.worker:
        worker(args.worker, json.loads(args.job.read_text()), args.worker_out)
        return
    if args.scorer:
        sys.path.insert(0, args.scorer)

    rows = load_rows(args)
    arms = [a.split("=", 1) for a in args.arm]
    kind = lambda name: next(k for k in ("chematic", "rdkit", "cosmolkit") if name.startswith(k))
    partial = args.output.with_suffix(".partial.jsonl")
    results: dict = {row["name"]: {} for row in rows}
    if partial.exists():
        for line in partial.read_text().splitlines():
            x = json.loads(line)
            if x["result"].get("prepared_mmff_only", False) != args.prepared_mmff_only:
                raise ValueError("partial results use a different MMFF benchmark protocol")
            if x["name"] in results:
                results[x["name"]][x["arm"]] = x["result"]
    by_name = {row["name"]: row for row in rows}
    tasks = [(row["name"], name, path) for row in rows for name, path in arms
             if name not in results[row["name"]]]

    def go(task):
        name, arm, path = task
        r = run_one(kind(arm), path, by_name[name], args)
        return name, arm, r

    with cf.ThreadPoolExecutor(args.jobs) as ex, partial.open("a") as sink:
        for name, arm, r in ex.map(go, tasks):
            r["scored"] = score(by_name[name], r.pop("attempts"))
            results[name][arm] = r
            sink.write(json.dumps({"name": name, "arm": arm, "result": r}) + "\n")
            sink.flush()
            per = sum(a["embed_ns"] + a.get("opt_ns", 0) for a in r["scored"]) / 1e9
            hits = sum(1 for a in r["scored"] if a.get("ok") and a.get("stereo_ok") and a.get("rms", 9) <= 1.0)
            print(f"{name[:40]:40s} {arm:18s} {r['outcome'][:20]:20s} n={len(r['scored']):2d} "
                  f"t={per:7.2f}s hit1A={hits}", flush=True)

    record = {
        "set": args.set,
        "host": {"platform": platform.platform(), "python": platform.python_version(),
                 "cpus": os.cpu_count()},
        "protocol": {"attempts": args.attempts, "budget_s": args.budget, "seed_schedule": "42*(k+1)",
                     "mmff_iters": ITERS, "jobs": args.jobs, "prepared_mmff_only": args.prepared_mmff_only,
                     "thresholds_A": THRESHOLDS,
                     "budgets_s": BUDGETS},
        "arms": {name: results[rows[0]["name"]].get(name, {}).get("version") for name, _ in arms},
        "summary": summarize(rows, results, [n for n, _ in arms], args.set),
        "molecules": [{k: v for k, v in row.items() if k not in ("reference",)}
                      | {"results": {arm: {k: v for k, v in r.items()}
                                     for arm, r in results[row["name"]].items()}}
                      for row in rows],
    }
    args.output.write_text(json.dumps(record, indent=1))
    print(json.dumps(record["summary"], indent=1))


if __name__ == "__main__":
    main()
