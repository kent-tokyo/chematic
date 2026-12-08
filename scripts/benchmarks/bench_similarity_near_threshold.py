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


def prepare(a):
    import chematic
    from rdkit import Chem, RDLogger
    from FPSim2 import FPSim2Engine
    from FPSim2.io import create_db_file

    RDLogger.DisableLog("rdApp.*")
    probe = chematic.PreparedFingerprintIndex
    accepted, rejected = [], 0
    with gzip.open(a.chemreps, "rt") as f:
        next(f)  # header
        for line in f:
            smi = line.split("\t")[1]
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
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "db.smi").write_text("\n".join(db) + "\n")
    with tempfile.TemporaryDirectory() as tmp:
        h5 = os.path.join(tmp, "db.h5")
        create_db_file(((s, i + 1) for i, s in enumerate(db)), h5, "smiles", "Morgan",
                       {"radius": 2, "fpSize": 2048})
        engine = FPSim2Engine(h5)
        near, rnd = [], []
        for pos, smi in enumerate(pool):
            hits = engine.similarity(smi, 0.90, n_workers=1)
            best = float(hits[0][1]) if len(hits) else 0.0
            exact = best >= 1.0
            if not exact and 0.99 <= best < 1.0 and len(near) < a.queries:
                near.append({"pool_position": pos, "smiles": smi, "best": best})
            if not exact and len(rnd) < a.queries:
                rnd.append({"pool_position": pos, "smiles": smi, "best": best})
            if len(near) >= a.queries and len(rnd) >= a.queries:
                break
    meta = {"db_rows": len(db), "rejected_before_quota": rejected,
            "near_queries": len(near), "random_queries": len(rnd),
            "pool_scanned": pos + 1}
    (a.out / "queries.json").write_text(json.dumps({"near": near, "random": rnd, "meta": meta}, indent=1))
    print(json.dumps(meta))


def worker(a):
    db = (a.out / "db.smi").read_text().split("\n")[:-1]
    queries = json.loads((a.out / "queries.json").read_text())
    order = [("near", i, q["smiles"]) for i, q in enumerate(queries["near"])]
    order += [("random", i, q["smiles"]) for i, q in enumerate(queries["random"])]
    shift = (a.block * 7) % len(order)
    order = order[shift:] + order[:shift]
    n = len(db)
    rec = {"arm": a.arm, "block": a.block}
    if a.arm == "fpsim2":
        from FPSim2 import FPSim2Engine
        from FPSim2.io import create_db_file
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        tmp = tempfile.mkdtemp()
        h5 = os.path.join(tmp, "db.h5")
        t = time.perf_counter()
        create_db_file(((s, i + 1) for i, s in enumerate(db)), h5, "smiles", "Morgan",
                       {"radius": 2, "fpSize": 2048})
        rec["build_s"] = time.perf_counter() - t
        t = time.perf_counter()
        engine = FPSim2Engine(h5)
        rec["load_s"] = time.perf_counter() - t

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
        if len(index) != n:
            raise ValueError("chematic index incomplete")

        def search(smi, thr):
            return index.search_threshold(smi, thr, k=n)

    first_set, first_i, first_smi = order[0]
    t = time.perf_counter_ns()
    hits = search(first_smi, 0.99)
    rec["first_query"] = {"set": first_set, "i": first_i, "threshold": 0.99,
                          "ms": (time.perf_counter_ns() - t) / 1e6, "hits": len(hits)}
    rows = []
    for thr in THRESHOLDS:
        for qset, i, smi in order:
            t = time.perf_counter_ns()
            hits = search(smi, thr)
            ms = (time.perf_counter_ns() - t) / 1e6
            rows.append({"set": qset, "i": i, "threshold": thr, "ms": ms,
                         "hits": sorted((h[0], round(h[1], 6)) for h in hits)})
    rec["queries"] = rows
    rec["peak_rss"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps(rec))


def run(a):
    out = []
    for block in range(a.blocks):
        arms = ARMS[block % 3:] + ARMS[: block % 3]
        for arm in arms:
            res = subprocess.run([sys.executable, __file__, "worker", "--out", str(a.out),
                                  "--arm", arm, "--block", str(block)],
                                 check=True, capture_output=True, text=True)
            rec = json.loads(res.stdout.strip().splitlines()[-1])
            out.append(rec)
            print(f"block {block} {arm}: build {rec['build_s']:.2f}s load {rec['load_s']:.2f}s "
                  f"first {rec['first_query']['ms']:.2f}ms", flush=True)
    (a.out / "raw.json").write_text(json.dumps(out))


def pct(v, q):
    v = sorted(v)
    return v[max(0, -(-len(v) * q // 100) - 1)]


def report(a):
    import chematic
    raw = json.loads((a.out / "raw.json").read_text())
    summary = {"host": {"platform": platform.platform(), "python": platform.python_version(),
                        "cpus": os.cpu_count(), "chematic": chematic.__version__},
               "arms": {}}
    # Agreement: chematic arms vs FPSim2, same block not needed (deterministic).
    ref = {}
    for rec in raw:
        if rec["arm"] == "fpsim2" and rec["block"] == 0:
            for r in rec["queries"]:
                ref[(r["set"], r["i"], r["threshold"])] = r["hits"]
    for arm in ARMS:
        recs = [r for r in raw if r["arm"] == arm]
        s = {"build_s": statistics.median(r["build_s"] for r in recs),
             "load_s": statistics.median(r["load_s"] for r in recs),
             "first_query_ms": statistics.median(r["first_query"]["ms"] for r in recs),
             "first_query_ms_all": [round(r["first_query"]["ms"], 3) for r in recs],
             "peak_rss": statistics.median(r["peak_rss"] for r in recs), "by": {}}
        diffs = 0
        for qset in ("near", "random"):
            for thr in THRESHOLDS:
                ms = [q["ms"] for r in recs for q in r["queries"]
                      if q["set"] == qset and q["threshold"] == thr]
                hits = [len(q["hits"]) for q in recs[0]["queries"]
                        if q["set"] == qset and q["threshold"] == thr]
                if not ms:
                    continue
                s["by"][f"{qset}@{thr}"] = {"median_ms": statistics.median(ms), "p95_ms": pct(ms, 95),
                                            "median_hits": statistics.median(hits), "calls": len(ms)}
        for q in recs[0]["queries"]:
            other = ref.get((q["set"], q["i"], q["threshold"]))
            if other is not None and [h[0] for h in q["hits"]] != [h[0] for h in other]:
                diffs += 1
        s["hit_id_differences_vs_fpsim2"] = diffs
        summary["arms"][arm] = s
    (a.out / "summary.json").write_text(json.dumps(summary, indent=1))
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
