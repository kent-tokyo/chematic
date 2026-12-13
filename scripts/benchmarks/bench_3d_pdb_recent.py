#!/usr/bin/env python3
"""Conformer quality against recent PDB ligand poses: chematic vs RDKit.

Input: the SDF written by ``fetch_pdb_recent_ligands.py`` (crystal heavy-atom
poses of recently released chemical components). A release date does not
establish that the molecular graphs or scaffolds are independent of development.
Each molecule is embedded from its SMILES alone, so the crystal pose is only
used for scoring.

Arms (all seed 42, one thread, ``--confs`` conformers, MMFF94 500 iterations
afterwards, UFF if MMFF94 cannot type the molecule):

* ``rdkit-v3``   RDKit ``EmbedMultipleConfs`` with ``ETKDGv3()``
* ``rdkit-v4``   RDKit ``EmbedMultipleConfs`` with ``ETKDGv4()``
* ``chematic``   ``mol.rdkit_embed_multiple_confs`` (ETKDGv3-compatible)
* ``rdkit-v3-postmin10`` (opt-in) minimize every candidate, sort by convergence
  and energy, then prune symmetry-aware heavy-atom RMSD to at most ten
* ``chematic-compact10-distance`` ``compact_conformer_ensemble`` with MMFF94's
  distance-dependent dielectric (ε = 4r) for minimization and ranking
* ``rdkit-v3-postmin10-distance`` (opt-in) ``rdkit-v3-postmin10`` with RDKit's
  own MMFF94 set to the same dielectric (``SetMMFFDielectricModel(2)``,
  constant 4): the RDKit counterpart of ``chematic-compact10-distance``
* ``chematic-compact10-distance-basin`` the same with ``first="basin"``
* ``chematic-v4`` ``mol.etkdg_v4_aio_embed_seeds`` (seeds 42..), only when
  the installed wheel has it

Scored with one RDKit build: symmetry-aware heavy-atom RMSD
(``rdMolAlign.GetBestRMS``) of each conformer to the crystal pose, before and
after MMFF94; best-of-first-k for k = 1, 5, 10, all; RMSD of the lowest-energy
optimized conformer; number of conformers left after 0.5 Å heavy-atom RMS
pruning (diversity); time per molecule.
"""
import argparse
import json
import hashlib
import io
import tempfile
import math
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SEED = 42
ITERS = 500
FF_UNSUPPORTED = "force-field-unsupported: neither MMFF94 nor UFF has complete parameters"
ARMS = ("rdkit-v3", "rdkit-v4", "chematic", "chematic-v4", "chematic-quality10", "chematic-compact10",
        "rdkit-v3-prune10", "chematic-compact10-distance", "rdkit-v3-postmin10-distance",
        "chematic-compact10-distance-basin")
SUPPORTED_ARMS = ARMS + ("rdkit-v3-postmin10",)


def parse_shard(value):
    try:
        parts = value.split("/")
        if len(parts) != 2:
            raise ValueError
        index, count = (int(part) for part in parts)
    except (AttributeError, ValueError) as error:
        raise ValueError("shard must have the form i/n") from error
    if count < 1 or index < 0 or index >= count:
        raise ValueError("shard must satisfy 0 <= i < n")
    return index, count


def parse_arms(value):
    arms = value.split(",")
    if not arms or any(arm not in SUPPORTED_ARMS for arm in arms):
        raise ValueError("arms contain an empty or unsupported name")
    if len(arms) != len(set(arms)):
        raise ValueError("arms must be unique")
    return arms


def parse_interpreters(entries, arms):
    result = {}
    for entry in entries:
        if "=" not in entry:
            raise ValueError("interpreter must have the form arm=python")
        arm, path = entry.split("=", 1)
        if arm not in arms or not path or arm in result:
            raise ValueError("interpreter arm must be selected and unique, with a nonempty path")
        if not Path(path).is_file() or not os.access(path, os.X_OK):
            raise ValueError(f"interpreter is not an executable file: {path}")
        result[arm] = path
    return result


def validate_worker_result(out, atom_count):
    """Check shapes and finiteness before RMSD or energy ranking."""
    if not isinstance(out, dict):
        raise ValueError("worker output must be an object")
    for key in ("embedded", "optimized", "status", "energy"):
        if not isinstance(out.get(key), list):
            raise ValueError(f"worker {key} must be an array")
    n = len(out["embedded"])
    if any(len(out[key]) != n for key in ("optimized", "status", "energy")):
        raise ValueError("worker conformer, status, and energy counts differ")
    if "embedded_available" in out and type(out["embedded_available"]) is not bool:
        raise ValueError("embedded_available must be boolean")
    for key in ("embed_s", "opt_s"):
        value = out.get(key)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
            raise ValueError(f"worker {key} must be finite and nonnegative")
    for status in out["status"]:
        if type(status) is not int:
            raise ValueError("worker status must be an integer")
    for energy in out["energy"]:
        if isinstance(energy, bool) or not isinstance(energy, (int, float)) or not math.isfinite(energy):
            raise ValueError("worker energy must be finite")
    if atom_count is None and n:
        if not isinstance(out["embedded"][0], list):
            raise ValueError("worker embedded conformer must be an array")
        atom_count = len(out["embedded"][0])
    for key in ("embedded", "optimized"):
        for conformer in out[key]:
            if not isinstance(conformer, list) or len(conformer) != atom_count:
                raise ValueError(f"worker {key} atom count differs from reference")
            for point in conformer:
                if not isinstance(point, list) or len(point) != 3:
                    raise ValueError("coordinates must be 3D vectors")
                if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in point):
                    raise ValueError("coordinates must be finite numbers")
    return out


def safe_output_path(output, source, force, interpreters=()):
    for protected in (source, *interpreters):
        if output.resolve() == protected.resolve():
            raise ValueError("output aliases an input or interpreter")
        try:
            if os.path.samefile(output, protected):
                raise ValueError("output aliases an input or interpreter")
        except FileNotFoundError:
            pass
    if output.exists() and not force:
        raise ValueError("output exists; use --force to replace it")
    if not output.parent.is_dir():
        raise ValueError("output parent directory does not exist")


def write_report_atomic(path, value):
    name = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix=f".{path.name}.", delete=False) as stream:
            name = stream.name
            json.dump(value, stream, indent=0, allow_nan=False)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(name, path)
        name = None
    finally:
        if name is not None:
            os.unlink(name)


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(data)
    return digest.hexdigest()


def sdf_records(path, chem):
    """Yield every delimited physical record, including invalid records.

    RDKit's whole-file supplier can silently omit a malformed final record.
    Isolating records retains their source positions for denominator reporting.
    """
    record = bytearray()
    index = 0
    with path.open("rb") as stream:
        for line in stream:
            record.extend(line)
            if line.strip() == b"$$$$":
                supplier = chem.ForwardSDMolSupplier(io.BytesIO(record))
                yield index, next(iter(supplier), None)
                index += 1
                record.clear()
    if record.strip():
        # Unterminated trailing data is not a complete SDF record.
        yield index, None


def validate_finite_scores(value):
    """Reject non-finite computed diagnostics before publishing evidence."""
    if isinstance(value, float) and not math.isfinite(value):
        raise ValueError("computed score is not finite")
    if isinstance(value, dict):
        for item in value.values():
            validate_finite_scores(item)
    elif isinstance(value, (tuple, list)):
        for item in value:
            validate_finite_scores(item)


def postmin_selection(mol, statuses, energies, limit=10, threshold=1.0):
    """Rank finite minima by convergence/energy and prune heavy-atom RMSD.

    RDKit computes the symmetry-aware alignment without moving the stored
    conformers. Self-matches are capped at 1000, as in compact pruning.
    """
    from rdkit.Chem import rdMolAlign

    order = sorted((i for i, energy in enumerate(energies) if math.isfinite(energy)),
                   key=lambda i: (statuses[i] != 0, energies[i], i))
    kept = []
    for i in order:
        if all(rdMolAlign.GetBestAlignmentTransform(
            mol, mol, prbCid=i, refCid=j, maxMatches=1000,
            symmetrizeConjugatedTerminalGroups=True)[0] >= threshold for j in kept):
            kept.append(i)
            if len(kept) == limit:
                break
    return kept


def worker(arm, smiles, confs, seed=SEED, optimized_only=False):
    out = {}
    if arm.startswith("rdkit"):
        import rdkit
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem

        RDLogger.DisableLog("rdApp.*")
        out["version"] = rdkit.__version__
        mh = Chem.AddHs(Chem.MolFromSmiles(smiles))
        heavy = mh.GetNumHeavyAtoms()
        p = AllChem.ETKDGv4() if arm == "rdkit-v4" else AllChem.ETKDGv3()
        p.randomSeed = seed
        p.numThreads = 1
        if arm == "rdkit-v3-prune10":
            # The RDKit recipe closest to compact_conformer_ensemble: prune at
            # 1.0 Å while embedding (seed order), MMFF94, keep the 10 lowest.
            p.pruneRmsThresh = 1.0
        t = time.perf_counter()
        ids = list(AllChem.EmbedMultipleConfs(mh, confs, p))
        out["embed_s"] = time.perf_counter() - t

        def grab(indices=None):
            chosen = range(len(ids)) if indices is None else indices
            return [[list(mh.GetConformer(ids[i]).GetAtomPosition(a)) for a in range(heavy)] for i in chosen]

        postmin = arm in ("rdkit-v3-postmin10", "rdkit-v3-postmin10-distance")
        if not (optimized_only and postmin):
            out["embedded"] = grab()
        t = time.perf_counter()
        if arm == "rdkit-v3-postmin10-distance" and AllChem.MMFFHasAllMoleculeParams(mh):
            # Same recipe as chematic-compact10-distance: MMFF94 with the
            # distance-dependent dielectric (model 2, epsilon 4) for
            # minimization and ranking, then energy order and 1.0 Å pruning.
            from rdkit.Chem import rdForceFieldHelpers as FH

            props = FH.MMFFGetMoleculeProperties(mh)
            props.SetMMFFDielectricModel(2)
            props.SetMMFFDielectricConstant(4.0)
            res = []
            for cid in ids:
                ff = FH.MMFFGetMoleculeForceField(mh, props, confId=cid)
                status = ff.Minimize(maxIts=ITERS)
                res.append((status, ff.CalcEnergy()))
            out["ff"] = "MMFF94-distance"
        elif AllChem.MMFFHasAllMoleculeParams(mh):
            res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=ITERS, numThreads=1)
            out["ff"] = "MMFF94"
        else:
            if not AllChem.UFFHasAllMoleculeParams(mh):
                raise SystemExit(FF_UNSUPPORTED)
            res = AllChem.UFFOptimizeMoleculeConfs(mh, maxIters=ITERS, numThreads=1)
            out["ff"] = "UFF"
        out["opt_s"] = time.perf_counter() - t
        out["status"] = [s for s, _ in res]
        out["energy"] = [e for _, e in res]
        if postmin:
            # Match the compact selection order after optimizing the same
            # number of unpruned candidates. Include selection in the cost.
            t = time.perf_counter()
            heavy_mol = Chem.RemoveHs(mh)
            keep = postmin_selection(heavy_mol, out["status"], out["energy"])
            out["opt_s"] += time.perf_counter() - t
            out["optimized"] = grab(keep)
            if optimized_only:
                out["embedded"] = out["optimized"]
                out["embedded_available"] = False
            else:
                out["embedded"] = [out["embedded"][i] for i in keep]
            for key in ("status", "energy"):
                out[key] = [out[key][i] for i in keep]
        else:
            out["optimized"] = grab()
        if arm == "rdkit-v3-prune10":
            keep = sorted(range(len(ids)), key=lambda i: (out["status"][i] != 0, out["energy"][i]))[:10]
            for key in ("status", "energy", "optimized"):
                out[key] = [out[key][i] for i in keep]
            out["embedded"] = [out["embedded"][i] for i in keep]
        return out

    import chematic as lib

    out["version"] = getattr(lib, "__version__", "?")
    mh = lib.from_smiles(smiles).add_hydrogens()
    heavy = lib.from_smiles(smiles).atom_count
    if arm in ("chematic-compact10", "chematic-compact10-distance", "chematic-compact10-distance-basin"):
        # compact_conformer_ensemble: the same 50 ETKDGv3 candidates as
        # ``chematic``, MMFF94, energy order, 1.0 Å symmetry-aware pruning, 10 kept.
        if not hasattr(mh, "compact_conformer_ensemble"):
            raise SystemExit("no-v4-api")
        t = time.perf_counter()
        try:
            extra = {"dielectric": "distance"} if "-distance" in arm else {}
            if arm.endswith("-basin"):
                extra["first"] = "basin"
            res = mh.compact_conformer_ensemble(10, candidates=confs, random_seed=seed, max_iters=ITERS, **extra)
        except ValueError as exc:
            if "MMFF94 unavailable" in str(exc) and "UFF is missing parameters for one or more atoms" in str(exc):
                raise SystemExit(FF_UNSUPPORTED) from exc
            raise
        out["embed_s"] = time.perf_counter() - t
        out["opt_s"] = 0.0
        out["ff"] = res["force_field"]
        out["status"] = [0 if c["converged"] else 1 for c in res["conformers"]]
        out["energy"] = [c["energy"] for c in res["conformers"]]
        out["embedded"] = out["optimized"] = [[list(p) for p in c["coordinates"][:heavy]]
                                              for c in res["conformers"]]
        out["embedded_available"] = False
        return out
    if arm == "chematic-quality10":
        # Existing quality profile: 2-4 seed batches of 10, MMFF94, energy-ranked
        # selection preferring candidates >= 1 Å apart; returns 10 optimized.
        t = time.perf_counter()
        try:
            res = mh.etkdg_embed_multiple_confs_mmff_best_gradient(10, random_seed=seed, max_mmff_iters=ITERS, diversity_rmsd=1.0)
        except TypeError:
            raise SystemExit("no-v4-api")
        out["embed_s"] = time.perf_counter() - t
        out["opt_s"] = 0.0
        out["ff"] = "MMFF94"
        out["status"] = [r[0] for r in res]
        out["energy"] = [r[1] for r in res]
        out["embedded"] = out["optimized"] = [[list(p) for p in r[2][:heavy]] for r in res]
        out["embedded_available"] = False
        return out
    t = time.perf_counter()
    if arm == "chematic":
        embedded = list(mh.rdkit_embed_multiple_confs(confs, random_seed=seed))
    else:
        if not hasattr(mh, "etkdg_v4_aio_embed_seeds"):
            raise SystemExit("no-v4-api")
        embedded = [c for c in mh.etkdg_v4_aio_embed_seeds(list(range(seed, seed + confs))) if c is not None]
    out["embed_s"] = time.perf_counter() - t
    out["embedded"] = [[list(p) for p in c[:heavy]] for c in embedded]
    t = time.perf_counter()
    res, out["ff"] = [], "MMFF94"
    for coords in embedded:
        try:
            res.append(mh.rdkit_mmff_optimize(coords, max_iters=ITERS))
        except ValueError:
            if not mh.rdkit_uff_has_all_params():
                raise SystemExit(FF_UNSUPPORTED)
            out["ff"] = "UFF"
            res = [mh.rdkit_uff_optimize(c, max_iters=ITERS) for c in embedded]
            break
    out["opt_s"] = time.perf_counter() - t
    out["status"] = [s for s, _, _ in res]
    out["energy"] = [e for _, e, _ in res]
    out["optimized"] = [[list(p) for p in c[:heavy]] for _, _, c in res]
    return out


INTERP = {}


def run(arm, row, confs, timeout, seed=SEED):
    env = os.environ.copy()
    env["RAYON_NUM_THREADS"] = "1"
    t = time.perf_counter()
    try:
        p = subprocess.run([INTERP.get(arm, sys.executable), "-s", __file__, "--worker", arm, row["smiles"], str(confs), str(seed)],
                           env=env, capture_output=True, text=True, timeout=timeout, check=False)
    except subprocess.TimeoutExpired:
        return {"outcome": "timeout", "wall_s": time.perf_counter() - t}
    except OSError as exc:
        return {"outcome": "worker_start_error", "error": str(exc)[:300],
                "wall_s": time.perf_counter() - t}
    if p.returncode:
        tail = (p.stderr.strip().splitlines() or [""])[-1][:300]
        outcome = ("force_field_unsupported" if tail == FF_UNSUPPORTED else
                   "unsupported" if "no-v4-api" in tail else "error")
        return {"outcome": outcome, "error": tail}
    try:
        out = validate_worker_result(json.loads(p.stdout), row.get("heavy_atoms"))
    except (ValueError, TypeError, KeyError) as exc:
        return {"outcome": "invalid_worker_output", "error": str(exc)[:300]}
    out["wall_s"] = time.perf_counter() - t
    out["outcome"] = "ok" if out["embedded"] else "embedding_failed"
    return out


def radius_of_gyration(coords):
    n = len(coords)
    centre = [sum(p[k] for p in coords) / n for k in range(3)]
    return (sum(sum((p[k] - centre[k]) ** 2 for k in range(3)) for p in coords) / n) ** 0.5


def score(ref, smiles, out):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign
    from rdkit.Geometry import Point3D

    def rmsds(confs):
        vals = []
        for coords in confs:
            m = Chem.MolFromSmiles(smiles)
            c = Chem.Conformer(m.GetNumAtoms())
            for i, p in enumerate(coords):
                c.SetAtomPosition(i, Point3D(*p))
            m.AddConformer(c, assignId=True)
            vals.append(rdMolAlign.GetBestRMS(m, ref, maxMatches=2000))
        return vals

    def prune_count(confs, thresh=0.5):
        # Greedy RMS pruning in conformer order, atom order fixed (no symmetry).
        m = Chem.MolFromSmiles(smiles)
        for coords in confs:
            c = Chem.Conformer(m.GetNumAtoms())
            for i, p in enumerate(coords):
                c.SetAtomPosition(i, Point3D(*p))
            m.AddConformer(c, assignId=True)
        if len(confs) < 2:
            return len(confs), [[] for _ in confs]
        flat = AllChem.GetConformerRMSMatrix(m, prealigned=False)

        def rms(i, j):
            i, j = max(i, j), min(i, j)
            return flat[i * (i - 1) // 2 + j]

        kept = []
        for cid in range(len(confs)):
            if all(rms(cid, k) >= thresh for k in kept):
                kept.append(cid)
        return len(kept), [[round(rms(i, j), 3) for j in range(i)] for i in range(len(confs))]

    s = {"n": len(out["embedded"]), "ff": out.get("ff"),
         "embed_s": out["embed_s"], "opt_s": out["opt_s"],
         "converged": sum(1 for x in out["status"] if x == 0)}
    s["rms_embedded"] = rmsds(out["embedded"]) if out.get("embedded_available", True) else None
    s["rms_optimized"] = rmsds(out["optimized"])
    energies = out["energy"]
    if energies:
        lowest = min(range(len(energies)), key=lambda i: float("inf") if energies[i] is None else energies[i])
        s["rms_lowest_energy"] = s["rms_optimized"][lowest]
    s["kept_0.5"], s["rms_matrix"] = prune_count(out["optimized"])
    s["energy"] = energies
    s["status"] = out["status"]
    s["rg"] = [radius_of_gyration(c) for c in out["optimized"]]
    return s


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        print(json.dumps(worker(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else SEED)))
        return
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sdf")
    ap.add_argument("--output", required=True)
    ap.add_argument("--confs", type=int, default=50)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--arms", default=",".join(ARMS))
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--timeout", type=float, default=300)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--interp", action="append", default=[],
                    help="arm=python: run that arm's worker with another interpreter")
    ap.add_argument("--shard", default="0/1", help="i/n: take every n-th molecule from i")
    ap.add_argument("--force", action="store_true", help="replace an existing output")
    args = ap.parse_args()

    try:
        if args.confs < 1 or args.jobs < 1 or (args.limit is not None and args.limit < 1):
            raise ValueError("confs, jobs and limit must be positive")
        if not math.isfinite(args.timeout) or args.timeout <= 0:
            raise ValueError("timeout must be finite and positive")
        if args.seed < 0 or args.seed + args.confs - 1 > 2**31 - 1:
            raise ValueError("seed range must fit a nonnegative signed 32-bit integer")
        shard, shards = parse_shard(args.shard)
        arms = parse_arms(args.arms)
        interpreters = parse_interpreters(args.interp, arms)
        source, output = Path(args.sdf), Path(args.output)
        if not source.is_file():
            raise ValueError("input SDF must be a regular file")
        worker_paths = (Path(sys.executable), *(Path(path) for path in interpreters.values()))
        safe_output_path(output, source, args.force, worker_paths)
        source_hash = sha256_file(source)
    except (ValueError, OSError) as exc:
        ap.error(str(exc))

    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    INTERP.clear()
    INTERP.update(interpreters)
    refs = []
    invalid_records = []
    for source_index, mol in sdf_records(source, Chem):
        if mol is None:
            invalid_records.append(source_index)
        else:
            refs.append((source_index, mol))
    source_records = len(refs) + len(invalid_records)
    if source_records == 0:
        ap.error("input SDF contains no records")
    refs = refs[shard::shards][:args.limit]

    def one(item):
        source_index, ref = item
        name = ref.GetProp("_Name") if ref.HasProp("_Name") else ""
        if not ref.HasProp("smiles") or not ref.GetProp("smiles").strip():
            return {"source_index": source_index, "name": name, "outcome": "missing_smiles",
                    "arms": {arm: {"outcome": "missing_smiles"} for arm in arms}}
        smiles = ref.GetProp("smiles")
        row = {"source_index": source_index, "name": name, "smiles": smiles,
               "heavy_atoms": ref.GetNumAtoms(), "arms": {}}
        for arm in arms:
            out = run(arm, row, args.confs, args.timeout, args.seed)
            if out["outcome"] == "ok":
                try:
                    scored = score(ref, smiles, out)
                    validate_finite_scores(scored)
                    out.update(scored)
                except (ValueError, RuntimeError, IndexError, TypeError, KeyError, ArithmeticError) as exc:
                    out = {"outcome": "score_error", "error": str(exc)[:300]}
            for key in ("embedded", "optimized"):
                out.pop(key, None)
            row["arms"][arm] = out
        return row

    rows = []
    with ThreadPoolExecutor(args.jobs) as pool:
        for i, row in enumerate(pool.map(one, refs)):
            rows.append(row)
            print(i, row["name"], {a: round(min(v.get("rms_optimized") or [99]), 2)
                                   for a, v in row["arms"].items()}, file=sys.stderr, flush=True)
    write_report_atomic(output, {"confs": args.confs, "seed": args.seed, "mmff_iters": ITERS,
                                 "input_sha256": source_hash, "source_records": source_records,
                                 "invalid_records": invalid_records, "shard": [shard, shards],
                                 "arms": arms, "jobs": args.jobs, "timeout_s": args.timeout,
                                 "limit": args.limit, "python": sys.version.split()[0],
                                 "platform": platform.platform(), "interpreters": interpreters,
                                 "rayon_num_threads": 1,
                                 "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
                                 "rows": rows})


if __name__ == "__main__":
    main()
