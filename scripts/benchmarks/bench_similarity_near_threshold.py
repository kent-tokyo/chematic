#!/usr/bin/env python3
"""Similarity search near Tanimoto 0.99 without exact matches: chematic vs FPSim2.

Subcommands:

``prepare``  Read a ChEMBL ``chemreps`` file, keep the first ``--rows`` SMILES
             that both RDKit and chematic's ``rdkit_ecfp4`` accept as the
             database, and pick queries from the next ``--pool`` accepted rows
             (never in the database) with a temporary FPSim2 index:
             ``near``: best database score in [0.99, 1.0), so there are hits at
             0.99 but no fingerprint-identical one; ``random``: the first pool
             rows without a score-1.0 database hit.
``worker``   One fresh process, one arm (``chematic``, ``chematic-sorted``,
             ``fpsim2``): build the index from the in-memory SMILES list
             (FPSim2: ``create_db_file`` to HDF5, then load), run the first
             query, then every query at every threshold. Times are separate:
             build, load, first query, later queries.
``run``      Alternate arms over ``--blocks`` fresh-process blocks.
``report``   Medians, p95, hit agreement; writes a JSON summary and prints a
             Markdown table.

Each query time covers query fingerprinting, the search and Python result
creation, all hits returned (``k`` = database size), one thread.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import math
import gzip
import json
import os
import platform
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

THRESHOLDS = (0.90, 0.95, 0.99)
ARMS = ("chematic-unsorted", "chematic-sorted", "fpsim2")


def dataset_inputs(out):
    """Read and validate the exact dataset used for every arm and block."""
    db_bytes = (out / "db.smi").read_bytes()
    query_bytes = (out / "queries.json").read_bytes()
    db_text = db_bytes.decode("utf-8")
    db = db_text.splitlines()
    if not db or any(not line.strip() for line in db):
        raise ValueError("database must contain nonempty SMILES rows")
    queries = json.loads(query_bytes)
    if not isinstance(queries, dict):
        raise ValueError("query file must be an object")
    for name in ("near", "random"):
        group = queries.get(name)
        if not isinstance(group, list) or not group:
            raise ValueError(f"query set {name} must be nonempty")
        positions = set()
        for q in group:
            if not isinstance(q, dict) or not isinstance(q.get("smiles"), str) or not q["smiles"].strip():
                raise ValueError(f"invalid SMILES in {name}")
            position = q.get("pool_position")
            if type(position) is not int or position < 0 or position in positions:
                raise ValueError(f"invalid or duplicate pool position in {name}")
            positions.add(position)
            best = q.get("best")
            if isinstance(best, bool) or not isinstance(best, (int, float)) or not math.isfinite(best) or not 0 <= best < 1:
                raise ValueError(f"invalid best similarity in {name}")
            if name == "near" and best < 0.99:
                raise ValueError("near query is below 0.99")
    signature = hashlib.sha256(db_bytes).hexdigest() + ":" + hashlib.sha256(query_bytes).hexdigest()
    return db, queries, signature


def valid_hits(hits, size, threshold):
    if not isinstance(hits, list):
        raise ValueError("hits must be a list")
    seen = set()
    normalized = []
    for hit in hits:
        if not isinstance(hit, (list, tuple)) or len(hit) != 2:
            raise ValueError("invalid hit entry")
        i, score = hit
        if type(i) is not int or not 0 <= i < size or i in seen:
            raise ValueError("duplicate or out-of-range hit ID")
        if isinstance(score, bool) or not isinstance(score, (float, int)) or not math.isfinite(score) or not 0 <= score <= 1:
            raise ValueError("invalid similarity score")
        if score + 1e-7 < threshold:
            raise ValueError("hit score is below threshold")
        seen.add(i)
        normalized.append((i, float(score)))
    return sorted(normalized)


def compare_records(raw, queries, db_size, signature):
    """Check every block, every arm, every expected query and exact hit IDs."""
    if not isinstance(raw, list) or not raw:
        raise ValueError("benchmark has no records")
    expected = {(group, i, threshold) for group in ("near", "random")
                for i in range(len(queries[group])) for threshold in THRESHOLDS}
    indexed = {}
    for rec in raw:
        arm, block = rec.get("arm"), rec.get("block")
        if arm not in ARMS or type(block) is not int or block < 0 or (block, arm) in indexed:
            raise ValueError("invalid or duplicate block/arm")
        if rec.get("dataset_signature") != signature:
            raise ValueError("dataset identity mismatch")
        for field in ("build_s", "load_s", "peak_rss"):
            value = rec.get(field)
            if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or value < 0:
                raise ValueError(f"invalid {field}")
        first = rec.get("first_query")
        if not isinstance(first, dict) or isinstance(first.get("ms"), bool) or not isinstance(first.get("ms"), (float, int)) or not math.isfinite(first["ms"]) or first["ms"] < 0:
            raise ValueError("invalid first query time")
        cells = {}
        for q in rec.get("queries", []):
            key = (q.get("set"), q.get("i"), q.get("threshold"))
            if type(q.get("i")) is not int or key not in expected or key in cells:
                raise ValueError("unexpected or duplicate query")
            ms = q.get("ms")
            if isinstance(ms, bool) or not isinstance(ms, (float, int)) or not math.isfinite(ms) or ms < 0:
                raise ValueError("invalid query timing")
            cells[key] = valid_hits(q.get("hits"), db_size, key[2])
        if set(cells) != expected:
            raise ValueError("incomplete query coverage")
        first_key = (first.get("set"), first.get("i"), first.get("threshold"))
        if type(first.get("i")) is not int or type(first.get("hits")) is not int or first_key not in expected:
            raise ValueError("invalid first query identity")
        first_hits = valid_hits(first.get("hit_pairs"), db_size, first_key[2])
        if first.get("hits") != len(first_hits) or first_hits != cells[first_key]:
            raise ValueError("first query results differ from repeated query")
        indexed[(block, arm)] = cells
    blocks = sorted({block for block, _ in indexed})
    if blocks != list(range(len(blocks))) or any((block, arm) not in indexed for block in blocks for arm in ARMS):
        raise ValueError("incomplete block/arm coverage")
    for arm in ARMS:
        recs = [record for record in raw if record["arm"] == arm]
        versions = {record.get("toolkit_version") for record in recs}
        hosts = {json.dumps(record.get("host"), sort_keys=True) for record in recs}
        rss_units = {record.get("rss_unit") for record in recs}
        if any(not isinstance(version, str) or not version for version in versions) or len(versions) != 1 or len(hosts) != 1 or "null" in hosts or len(rss_units) != 1 or None in rss_units:
            raise ValueError("toolkit version, host or RSS unit changed across blocks")
    if len({json.dumps(record.get("host"), sort_keys=True) for record in raw}) != 1:
        raise ValueError("benchmark arms ran on different hosts")
    baseline = indexed[(0, "fpsim2")]
    for block in blocks[1:]:
        if indexed[(block, "fpsim2")] != baseline:
            raise ValueError("FPSim2 reference results changed across blocks")
    differences = {arm: {"query_id_mismatches": 0, "query_score_mismatches": 0,
                         "max_score_difference": 0.0, "queries_compared": 0} for arm in ARMS}
    for block in blocks:
        for arm in ARMS:
            for key in sorted(expected):
                candidate, reference = indexed[(block, arm)][key], indexed[(block, "fpsim2")][key]
                d = differences[arm]
                d["queries_compared"] += 1
                if [x[0] for x in candidate] != [x[0] for x in reference]:
                    d["query_id_mismatches"] += 1
                else:
                    delta = max((abs(a[1] - b[1]) for a, b in zip(candidate, reference)), default=0.0)
                    d["max_score_difference"] = max(d["max_score_difference"], delta)
                    d["query_score_mismatches"] += delta > 1e-6
    return differences


def prepare(a):
    if any(x <= 0 for x in (a.rows, a.pool, a.queries)):
        raise ValueError("rows, pool, and queries must be positive")
    if a.chemreps.resolve() in {(a.out / name).resolve() for name in ("db.smi", "queries.json")}:
        raise ValueError("output would overwrite input")
    import chematic
    from rdkit import Chem, RDLogger
    from FPSim2 import FPSim2Engine
    from FPSim2.io import create_db_file

    RDLogger.DisableLog("rdApp.*")
    probe = chematic.PreparedFingerprintIndex
    accepted, rejected = [], 0
    with gzip.open(a.chemreps, "rt") as f:
        if not next(f, None):
            raise ValueError("empty input file")
        for line_number, line in enumerate(f, 2):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2 or not fields[1].strip():
                raise ValueError(f"invalid SMILES row at line {line_number}")
            smi = fields[1].strip()
            ok = Chem.MolFromSmiles(smi) is not None
            if ok:
                idx = probe.from_smiles([smi], fp="rdkit_ecfp4")
                ok = len(idx) == 1
            if ok:
                accepted.append(smi)
            else:
                rejected += 1
            if len(accepted) >= a.rows + a.pool:
                break
    db, pool = accepted[: a.rows], accepted[a.rows:]
    if len(db) != a.rows or len(pool) != a.pool:
        raise ValueError("input contains fewer accepted molecules than requested")
    with tempfile.TemporaryDirectory() as tmp:
        h5 = os.path.join(tmp, "db.h5")
        create_db_file(((s, i + 1) for i, s in enumerate(db)), h5, "smiles", "Morgan",
                       {"radius": 2, "fpSize": 2048})
        engine = FPSim2Engine(h5)
        if len(engine.fps) != len(db):
            raise ValueError("FPSim2 index incomplete during query selection")
        near, rnd = [], []
        for pos, smi in enumerate(pool):
            hits = engine.similarity(smi, 0.90, n_workers=1)
            best = max((float(hit[1]) for hit in hits), default=0.0)
            if not math.isfinite(best) or not 0 <= best <= 1:
                raise ValueError("invalid FPSim2 candidate score")
            exact = best >= 1.0
            if not exact and 0.99 <= best < 1.0 and len(near) < a.queries:
                near.append({"pool_position": pos, "smiles": smi, "best": best})
            if not exact and len(rnd) < a.queries:
                rnd.append({"pool_position": pos, "smiles": smi, "best": best})
            if len(near) >= a.queries and len(rnd) >= a.queries:
                break
    if len(near) != a.queries or len(rnd) != a.queries:
        raise ValueError("query pool did not meet the requested quotas")
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "db.smi").write_text("\n".join(db) + "\n")
    meta = {"db_rows": len(db), "rejected_before_quota": rejected,
            "near_queries": len(near), "random_queries": len(rnd),
            "pool_scanned": pos + 1}
    (a.out / "queries.json").write_text(json.dumps({"near": near, "random": rnd, "meta": meta}, indent=1))
    print(json.dumps(meta))


def worker(a):
    if a.block < 0:
        raise ValueError("block must be nonnegative")
    db, queries, signature = dataset_inputs(a.out)
    order = [("near", i, q["smiles"]) for i, q in enumerate(queries["near"])]
    order += [("random", i, q["smiles"]) for i, q in enumerate(queries["random"])]
    shift = (a.block * 7) % len(order)
    order = order[shift:] + order[:shift]
    n = len(db)
    rec = {"arm": a.arm, "block": a.block, "dataset_signature": signature,
           "host": {"platform": platform.platform(), "python": platform.python_version()},
           "rss_unit": "bytes" if sys.platform == "darwin" else "KiB"}
    if a.arm == "fpsim2":
        from FPSim2 import FPSim2Engine
        from FPSim2.io import create_db_file
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        tmp = tempfile.TemporaryDirectory()
        h5 = os.path.join(tmp.name, "db.h5")
        t = time.perf_counter()
        create_db_file(((s, i + 1) for i, s in enumerate(db)), h5, "smiles", "Morgan",
                       {"radius": 2, "fpSize": 2048})
        rec["build_s"] = time.perf_counter() - t
        t = time.perf_counter()
        engine = FPSim2Engine(h5)
        rec["load_s"] = time.perf_counter() - t
        if len(engine.fps) != n:
            raise ValueError("FPSim2 index incomplete")
        rec["toolkit_version"] = importlib.metadata.version("FPSim2")
        rec["rdkit_version"] = engine.rdkit_ver

        def search(smi, thr):
            r = engine.similarity(smi, thr, n_workers=1)
            return [(int(i) - 1, float(s)) for i, s in r]
    else:
        import chematic
        t = time.perf_counter()
        index = chematic.PreparedFingerprintIndex.from_smiles(
            db, fp="rdkit_ecfp4", population_sorted=a.arm == "chematic-sorted")
        rec["build_s"] = time.perf_counter() - t
        rec["load_s"] = 0.0
        rec["toolkit_version"] = chematic.__version__
        if len(index) != n:
            raise ValueError("chematic index incomplete")

        def search(smi, thr):
            return index.search_threshold(smi, thr, k=n)

    first_set, first_i, first_smi = order[0]
    t = time.perf_counter_ns()
    hits = search(first_smi, 0.99)
    rec["first_query"] = {"set": first_set, "i": first_i, "threshold": 0.99,
                          "ms": (time.perf_counter_ns() - t) / 1e6, "hits": len(hits),
                          "hit_pairs": valid_hits([[int(h[0]), float(h[1])] for h in hits], n, 0.99)}
    rows = []
    for thr in THRESHOLDS:
        for qset, i, smi in order:
            t = time.perf_counter_ns()
            hits = search(smi, thr)
            ms = (time.perf_counter_ns() - t) / 1e6
            rows.append({"set": qset, "i": i, "threshold": thr, "ms": ms,
                         "hits": valid_hits([[int(h[0]), float(h[1])] for h in hits], n, thr)})
    rec["queries"] = rows
    rec["peak_rss"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if dataset_inputs(a.out)[2] != signature:
        raise ValueError("dataset changed during worker execution")
    print(json.dumps(rec, allow_nan=False))


def run(a):
    if a.blocks <= 0:
        raise ValueError("blocks must be positive")
    _, queries, signature = dataset_inputs(a.out)
    out = []
    for block in range(a.blocks):
        arms = ARMS[block % 3:] + ARMS[: block % 3]
        for arm in arms:
            res = subprocess.run([sys.executable, __file__, "worker", "--out", str(a.out),
                                  "--arm", arm, "--block", str(block)],
                                 check=True, capture_output=True, text=True,
                                 env={**os.environ, "RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
                                      "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
            rec = json.loads(res.stdout.strip().splitlines()[-1])
            out.append(rec)
            print(f"block {block} {arm}: build {rec['build_s']:.2f}s load {rec['load_s']:.2f}s "
                  f"first {rec['first_query']['ms']:.2f}ms", flush=True)
    if dataset_inputs(a.out)[2] != signature:
        raise ValueError("dataset changed during run")
    db, _, _ = dataset_inputs(a.out)
    compare_records(out, queries, len(db), signature)
    (a.out / "raw.json").write_text(json.dumps(out, allow_nan=False))


def pct(v, q):
    v = sorted(v)
    return v[max(0, -(-len(v) * q // 100) - 1)]


def report(a):
    raw = json.loads((a.out / "raw.json").read_text())
    db, queries, signature = dataset_inputs(a.out)
    comparisons = compare_records(raw, queries, len(db), signature)
    summary = {"dataset_signature": signature, "score_tolerance": 1e-6, "host": {"scope": "report process", "platform": platform.platform(), "python": platform.python_version(),
                        "cpus": os.cpu_count()},
               "arms": {}}
    for arm in ARMS:
        recs = [r for r in raw if r["arm"] == arm]
        s = {"build_s": statistics.median(r["build_s"] for r in recs),
             "load_s": statistics.median(r["load_s"] for r in recs),
             "first_query_ms": statistics.median(r["first_query"]["ms"] for r in recs),
             "first_query_ms_all": [round(r["first_query"]["ms"], 3) for r in recs],
             "peak_rss": statistics.median(r["peak_rss"] for r in recs), "by": {}}
        for qset in ("near", "random"):
            for thr in THRESHOLDS:
                ms = [q["ms"] for r in recs for q in r["queries"]
                      if q["set"] == qset and q["threshold"] == thr]
                hits = [len(q["hits"]) for r in recs for q in r["queries"]
                        if q["set"] == qset and q["threshold"] == thr]
                if not ms:
                    continue
                s["by"][f"{qset}@{thr}"] = {"median_ms": statistics.median(ms), "p95_ms": pct(ms, 95),
                                            "median_hits": statistics.median(hits), "calls": len(ms)}
        s.update(comparisons[arm])
        s["hit_id_differences_vs_fpsim2"] = comparisons[arm]["query_id_mismatches"]
        s["toolkit_versions"] = sorted({r.get("toolkit_version", "unknown") for r in recs})
        s["peak_rss_unit"] = recs[0].get("rss_unit", "unknown")
        summary["arms"][arm] = s
    (a.out / "summary.json").write_text(json.dumps(summary, indent=1, allow_nan=False))
    print("| Arm | Build s | Load s | First query ms | " +
          " | ".join(f"{k} median/p95 ms" for k in summary["arms"]["fpsim2"]["by"]) + " | ID diffs |")
    for arm, s in summary["arms"].items():
        cells = " | ".join(f"{v['median_ms']:.3f} / {v['p95_ms']:.3f}" for v in s["by"].values())
        print(f"| {arm} | {s['build_s']:.2f} | {s['load_s']:.2f} | {s['first_query_ms']:.3f} | {cells} | "
              f"{s['hit_id_differences_vs_fpsim2']} |")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    pp = sub.add_parser("prepare")
    pp.add_argument("--chemreps", type=Path, required=True)
    pp.add_argument("--rows", type=int, default=1_000_000)
    pp.add_argument("--pool", type=int, default=200_000)
    pp.add_argument("--queries", type=int, default=50)
    pw = sub.add_parser("worker")
    pw.add_argument("--arm", choices=ARMS, required=True)
    pw.add_argument("--block", type=int, default=0)
    pr = sub.add_parser("run")
    pr.add_argument("--blocks", type=int, default=3)
    sub.add_parser("report")
    for s in (pp, pw, pr, sub.choices["report"]):
        s.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    {"prepare": prepare, "worker": worker, "run": run, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()
