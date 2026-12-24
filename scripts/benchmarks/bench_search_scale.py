#!/usr/bin/env python3
"""Fingerprint similarity search at one and ten million molecules.

Compares chematic ``PreparedFingerprintIndex``, FPSim2 and RDKit
``BulkTanimotoSimilarity`` on the same SMILES rows with 2048-bit radius-2
Morgan fingerprints, and grades every hit list against an exact brute-force
referee computed with integer popcounts in NumPy.

Subcommands (run in this order):

``preflight`` checks an explicit disk budget without reserving space. Include
             temporary files and all indexes in the budget.
``prepare``  Fingerprint the first ``--rows`` RDKit-readable SMILES of a
             one-SMILES-per-line file in ``--workers`` processes. Writes
             ``db.smi``, ``fps.bin`` (packed RDKit bits, 256 bytes per row) and
             ``queries.json``: half are database rows at evenly spaced
             positions (``inside``), half are readable rows from
             ``--query-start-line`` on (``outside``, never in the database).
``referee-stream`` computes the same reference in bounded chunks without
             retaining ``fps.bin``; use ``prepare --omit-fingerprints``.
``referee``  For each query, the exact intersection popcount with every row
             (``ref/q<i>.npy``, uint16). A row is a hit at threshold ``t``
             when ``c * 100 >= round(t * 100) * (a + b - c)``: integer
             arithmetic, no rounding.
``build``    Build the persistent index of one arm: chematic snapshot
             (``from_smiles`` with all cores, then ``save_snapshot``) or FPSim2
             HDF5 (``create_db_file``). RDKit has no persistent index.
``run``      Fresh worker process per arm and block, page cache dropped
             before each worker when ``sudo -n`` is available. Each worker
             reports: fresh-process first answer (from before ``import``
             through index load and the first query), per-query latency on one thread
             at every threshold, total time for all queries with 1/2/4…
             threads, peak RSS, and hit-list differences from the referee.
``report``   Medians over blocks; ``summary.json`` and a Markdown table.

Timing covers query fingerprinting, the search and Python result creation
with every hit returned. Page-cache state is recorded separately; an undropped
cache must not be interpreted as a cold-disk result. Each RDKit search is one ``BulkTanimotoSimilarity``
call plus a NumPy threshold filter; its cold path parses and fingerprints the
database because RDKit has no on-disk index.
"""
from __future__ import annotations

import time

PROCESS_START = time.perf_counter()

import argparse
import contextlib
import hashlib
import json
import math
import os
import platform
import resource
import shutil
import statistics
import subprocess
import tempfile
import sys
from pathlib import Path

THRESHOLDS = (0.3, 0.5, 0.7, 0.9, 0.99, 1.0)
TOPK = 10
TOPK_THRESHOLD = 0.3
ARMS = ("chematic", "fpsim2", "rdkit")
FP_BYTES = 256


def peak_rss_kib():
    """Normalize getrusage's bytes on macOS and KiB on Linux to KiB."""
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value // 1024 if sys.platform == "darwin" else value


def rdkit_fp_bytes(smiles_list):
    """Packed 2048-bit Morgan radius-2 bits, or None for unreadable SMILES."""
    import numpy as np
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi) if smi else None
        out.append(None if mol is None else np.packbits(gen.GetFingerprintAsNumPy(mol)).tobytes())
    return out


def _chunk_worker(chunk):
    return chunk, rdkit_fp_bytes(chunk)


def read_chunks(path, size, start=0):
    chunk = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line_number, line in enumerate(f):
            if line_number < start:
                continue
            chunk.append(line.split()[0] if line.strip() else "")
            if len(chunk) == size:
                yield chunk
                chunk = []
    if chunk:
        yield chunk


def preflight(a):
    """Report whether the caller's storage budget fits without writing data.

    The budget must include all indexes, referee outputs and temporary files;
    free space is a point-in-time observation, not a reservation.
    """
    if a.required_gib <= 0 or a.reserve_gib < 0:
        raise ValueError("required GiB must be positive and reserve nonnegative")
    if not a.out.is_dir():
        raise ValueError("output directory must already exist")
    usage = shutil.disk_usage(a.out)
    required = (a.required_gib + a.reserve_gib) * 1024**3
    result = {"output_directory": str(a.out.resolve()), "free_bytes": usage.free,
              "required_bytes": a.required_gib * 1024**3,
              "reserve_bytes": a.reserve_gib * 1024**3,
              "enough_space": usage.free >= required,
              "space_reserved": False}
    print(json.dumps(result))
    if not result["enough_space"]:
        raise RuntimeError("insufficient free space for the requested budget and reserve")


def prepare(a):
    import multiprocessing as mp

    if a.rows <= 0 or a.queries < 2 or a.queries % 2 or a.query_stride <= 0:
        raise ValueError("rows and query stride must be positive and queries a positive even number")
    a.out.mkdir(parents=True, exist_ok=True)
    # Never truncate a prior benchmark run, including an existing reference
    # fingerprint file when this run omits fingerprints.
    for name in ("db.smi", "fps.bin", "queries.json"):
        if (a.out / name).exists():
            raise FileExistsError(f"{name} already exists; use a new output directory")
    reserve_gib = getattr(a, "reserve_gib", 2)
    if reserve_gib < 0:
        raise ValueError("reserve GiB must be nonnegative")
    reserve = reserve_gib * 1024**3
    # This is only the known lower bound for the raw fingerprint file; the
    # full run needs more space for SMILES, indexes and the referee outputs.
    fingerprint_bytes = 0 if getattr(a, "omit_fingerprints", False) else a.rows * FP_BYTES
    if shutil.disk_usage(a.out).free < reserve + fingerprint_bytes:
        raise RuntimeError("insufficient disk space for fingerprint output and reserve")
    accepted = rejected = 0
    half = a.queries // 2
    positions = {round(i * (a.rows - 1) / (half - 1)) if half > 1 else 0 for i in range(half)}
    inside_rows = {}
    outside = []
    single_pass = getattr(a, "single_pass", False)
    line_number = 0
    done = False
    db_hash = hashlib.sha256()
    t = time.perf_counter()
    fp_output = (contextlib.nullcontext(None) if getattr(a, "omit_fingerprints", False)
                 else open(a.out / "fps.bin", "xb"))
    with mp.Pool(a.workers) as pool, open(a.out / "db.smi", "x", encoding="utf-8", newline="\n") as db, fp_output as fps:
        for chunk, bits in pool.imap(_chunk_worker, read_chunks(a.smiles, 20_000)):
            # Other processes can consume space after the initial check.
            if shutil.disk_usage(a.out).free < reserve:
                raise RuntimeError("disk reserve exhausted during preparation; partial outputs retained")
            for smi, fp in zip(chunk, bits):
                if accepted == a.rows:
                    if not single_pass:
                        break
                    if a.query_start_line < accepted + rejected:
                        raise ValueError("outside query range overlaps the database source rows")
                    if (line_number >= a.query_start_line and
                            (line_number - a.query_start_line) % a.query_stride == 0 and fp is not None):
                        outside.append({"set": "outside", "smiles": smi})
                        if len(outside) == half:
                            done = True
                            break
                    line_number += 1
                    continue
                if fp is None:
                    rejected += 1
                    line_number += 1
                    continue
                row = smi + "\n"
                db.write(row)
                db_hash.update(row.encode("utf-8"))
                if accepted in positions:
                    inside_rows[accepted] = smi
                if fps is not None:
                    fps.write(fp)
                accepted += 1
                line_number += 1
            if done or (accepted == a.rows and not single_pass):
                pool.terminate()
                break
    if accepted != a.rows:
        raise ValueError(f"only {accepted} readable rows before end of input")
    if a.query_start_line < accepted + rejected:
        raise ValueError("outside query range overlaps the database source rows")
    inside = [{"set": "inside", "db_position": p, "smiles": inside_rows[p]}
              for p in (round(i * (a.rows - 1) / (half - 1)) if half > 1 else 0 for i in range(half))]
    if not single_pass:
        for chunk in read_chunks(a.smiles, a.query_stride, a.query_start_line):
            smi = chunk[0]
            if rdkit_fp_bytes([smi])[0] is not None:
                outside.append({"set": "outside", "smiles": smi})
            if len(outside) == half:
                break
    if len(outside) != half:
        raise ValueError("not enough readable query rows after --query-start-line")
    meta = {"db_rows": accepted, "rejected_before_quota": rejected,
            "prepare_s": time.perf_counter() - t,
            "db_sha256": db_hash.hexdigest(),
            "fingerprints_stored": fps is not None}
    with (a.out / "queries.json").open("x", encoding="utf-8") as output:
        output.write(json.dumps({"queries": inside + outside, "meta": meta}, indent=1))
    print(json.dumps(meta))


def load_dataset(out):
    q = json.loads((out / "queries.json").read_text())
    return q["queries"], q["meta"]


def db_matrix(out, rows):
    import numpy as np
    return np.memmap(out / "fps.bin", dtype=np.uint8, mode="r", shape=(rows, FP_BYTES))


def referee(a):
    import numpy as np

    queries, meta = load_dataset(a.out)
    n = meta["db_rows"]
    fps = db_matrix(a.out, n)
    (a.out / "ref").mkdir(exist_ok=True)
    pop = np.empty(n, dtype=np.uint16)
    step = 500_000
    for s in range(0, n, step):
        pop[s:s + step] = np.bitwise_count(fps[s:s + step]).sum(axis=1, dtype=np.uint16)
    np.save(a.out / "ref" / "pop.npy", pop)
    counts = {}
    for i, q in enumerate(queries):
        qfp = np.frombuffer(rdkit_fp_bytes([q["smiles"]])[0], dtype=np.uint8)
        c = np.empty(n, dtype=np.uint16)
        for s in range(0, n, step):
            c[s:s + step] = np.bitwise_count(fps[s:s + step] & qfp).sum(axis=1, dtype=np.uint16)
        np.save(a.out / "ref" / f"q{i}.npy", c)
        b = int(np.bitwise_count(qfp).sum())
        counts[str(i)] = {str(t): int(expected_mask(c, pop, b, t).sum()) for t in THRESHOLDS}
    (a.out / "ref" / "query_pop.json").write_text(json.dumps(
        [int(np.bitwise_count(np.frombuffer(rdkit_fp_bytes([q["smiles"]])[0], dtype=np.uint8)).sum())
         for q in queries]))
    (a.out / "ref" / "hit_counts.json").write_text(json.dumps(counts, indent=1))
    print(json.dumps(counts))


def referee_stream(a):
    """Build the exact integer referee in bounded chunks without fps.bin."""
    import numpy as np

    if a.chunk_size < 1:
        raise ValueError("chunk size must be positive")
    queries, meta = load_dataset(a.out)
    n = meta["db_rows"]
    if n < 1 or not queries:
        raise ValueError("dataset and query set must be nonempty")
    expected_digest = meta.get("db_sha256")
    raw_queries = rdkit_fp_bytes([q["smiles"] for q in queries])
    if any(fp is None for fp in raw_queries):
        raise ValueError("invalid query SMILES")
    query_fps = [np.frombuffer(fp, dtype=np.uint8) for fp in raw_queries]
    qpop = [int(np.bitwise_count(fp).sum()) for fp in query_fps]
    final = a.out / "ref"
    if final.exists():
        raise FileExistsError("ref already exists; use a new output directory")
    # Publish only complete reference sets; close mappings before cleanup or
    # renaming, including on failure (required on Windows).
    with tempfile.TemporaryDirectory(prefix="ref-stream-", dir=a.out) as tmp:
        temp = Path(tmp)
        mappings = []
        try:
            pop = np.lib.format.open_memmap(temp / "pop.npy", mode="w+", dtype=np.uint16, shape=(n,))
            mappings.append(pop)
            intersections = []
            for i, population in enumerate(qpop):
                # An intersection can never contain more bits than its query.
                dtype = np.uint8 if getattr(a, "compact", False) and population <= 255 else np.uint16
                mapping = np.lib.format.open_memmap(temp / f"q{i}.npy", mode="w+", dtype=dtype, shape=(n,))
                intersections.append(mapping)
                mappings.append(mapping)
            digest = hashlib.sha256()
            position = 0
            # Hash the same bytes that supply fingerprints, so an input file
            # changed during processing cannot pass a separate earlier check.
            with (a.out / "db.smi").open("rb") as source:
                chunk = []
                for raw_line in source:
                    digest.update(raw_line)
                    line = raw_line.decode("utf-8").strip()
                    chunk.append(line.split()[0] if line else "")
                    if len(chunk) == a.chunk_size:
                        position = _stream_reference_chunk(chunk, position, n, pop, intersections, query_fps)
                        chunk = []
                if chunk:
                    position = _stream_reference_chunk(chunk, position, n, pop, intersections, query_fps)
            if position != n:
                raise ValueError("database row count differs from metadata")
            if expected_digest is not None and digest.hexdigest() != expected_digest:
                raise ValueError("database hash differs from metadata")
            counts = {str(i): {str(t): int(expected_mask(c, pop, qpop[i], t).sum())
                               for t in THRESHOLDS} for i, c in enumerate(intersections)}
            (temp / "query_pop.json").write_text(json.dumps(qpop))
            (temp / "hit_counts.json").write_text(json.dumps(counts, indent=1))
            for mapping in mappings:
                mapping.flush()
        finally:
            for mapping in mappings:
                mapping._mmap.close()
        temp.rename(final)
    print(json.dumps(counts))


def _stream_reference_chunk(chunk, position, total, pop, intersections, query_fps):
    import numpy as np

    end = position + len(chunk)
    if end > total:
        raise ValueError("database row count exceeds metadata")
    raw = rdkit_fp_bytes(chunk)
    if any(fp is None for fp in raw):
        raise ValueError("database contains invalid SMILES")
    matrix = np.frombuffer(b"".join(raw), dtype=np.uint8).reshape(len(raw), FP_BYTES)
    pop[position:end] = np.bitwise_count(matrix).sum(axis=1, dtype=np.uint16)
    for fp, counts in zip(query_fps, intersections):
        counts[position:end] = np.bitwise_count(matrix & fp).sum(axis=1, dtype=np.uint16)
    return end


def _score_dtype(c, pop, b, t):
    """Use exact int32 arithmetic for the normal uint16 reference arrays."""
    import numpy as np
    # uint16 values, a 2048-bit query, and thresholds in [0, 1] cannot
    # overflow signed 32-bit even before validating physical bit counts.
    # Preserve the old int64 behavior for other callers and input types.
    if (c.dtype in (np.dtype(np.uint8), np.dtype(np.uint16)) and pop.dtype == np.uint16
            and isinstance(b, (int, np.integer)) and 0 <= b <= 2048
            and 0 <= t <= 1):
        return np.int32
    return np.int64


def expected_mask(c, pop, b, t):
    dtype = _score_dtype(c, pop, b, t)
    c = c.astype(dtype)
    union = pop.astype(dtype) + b - c
    num = round(t * 100)
    # Two empty fingerprints have no defined similarity; no tool returns them.
    return (c * 100 >= num * union) & (union > 0)


def build(a):
    if a.build_threads is None or a.build_threads < 1:
        raise ValueError("build threads must be positive")
    if a.portable and a.arm != "chematic":
        raise ValueError("portable snapshots are only supported by the chematic arm")
    queries, meta = load_dataset(a.out)
    n = meta["db_rows"]
    t = time.perf_counter()
    rec = {"arm": a.arm, "rows": n}
    if a.arm == "chematic":
        import chematic
        db = (a.out / "db.smi").read_text().splitlines()
        index = chematic.PreparedFingerprintIndex.from_smiles(
            db, fp="rdkit_ecfp4", population_sorted=True, threads=a.build_threads)
        rec["index_s"] = time.perf_counter() - t
        rec["failed_rows"] = len(index.failed_indices())
        del db
        t2 = time.perf_counter()
        if a.portable:
            index.save_snapshot(a.out / "chematic.snap", portable=True, max_metadata_bytes=1 << 34)
        else:
            index.save_snapshot(a.out / "chematic.snap", max_metadata_bytes=1 << 34)
        rec["save_s"] = time.perf_counter() - t2
        rec["file_bytes"] = (a.out / "chematic.snap").stat().st_size
        rec["version"] = chematic.__version__
        rec["build_threads"] = a.build_threads
        rec["portable"] = a.portable
    elif a.arm == "fpsim2":
        import importlib.metadata
        from FPSim2.io import create_db_file
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        with open(a.out / "db.smi") as f:
            create_db_file(((line.rstrip("\n"), i + 1) for i, line in enumerate(f)),
                           str(a.out / "fpsim2.h5"), "smiles", "Morgan", {"radius": 2, "fpSize": 2048})
        rec["index_s"] = time.perf_counter() - t
        rec["file_bytes"] = (a.out / "fpsim2.h5").stat().st_size
        rec["version"] = importlib.metadata.version("FPSim2")
        rec["build_threads"] = 1
    else:
        raise ValueError("only chematic and fpsim2 have a persistent index")
    rec["build_s"] = time.perf_counter() - t
    rec["peak_rss_kib"] = peak_rss_kib()
    (a.out / f"build-{a.arm}.json").write_text(json.dumps(rec, indent=1))
    print(json.dumps(rec))


def verified_database_rows(path, meta):
    """Read exactly the dataset whose digest and row count were recorded."""
    digest = hashlib.sha256()
    rows = []
    with path.open("rb") as source:
        for line in source:
            digest.update(line)
            if not line.endswith(b"\n"):
                raise ValueError("database row missing newline")
            rows.append(line[:-1].decode("utf-8"))
    if len(rows) != meta["db_rows"] or digest.hexdigest() != meta["db_sha256"]:
        raise ValueError("database row count or hash differs from prepared dataset")
    return rows


def worker(a):
    if a.snapshot is not None and a.arm != "chematic":
        raise ValueError("a snapshot path is only supported by the chematic arm")
    memory_threads = getattr(a, "build_in_memory", None)
    if memory_threads is not None and (a.arm != "chematic" or a.snapshot is not None or memory_threads < 1):
        raise ValueError("in-memory construction requires the chematic arm, positive threads and no snapshot")
    queries, meta = load_dataset(a.out)
    n = meta["db_rows"]
    rec = {"arm": a.arm, "block": a.block, "rows": n,
           "host": {"platform": platform.platform(), "python": platform.python_version(),
                    "cpus": os.cpu_count()}}
    first = queries[(a.block * 7) % len(queries)]["smiles"]
    t_import = time.perf_counter()
    if a.arm == "chematic":
        import chematic
        rec["import_s"] = time.perf_counter() - t_import
        t = time.perf_counter()
        if memory_threads is None:
            index = chematic.PreparedFingerprintIndex.load_snapshot(
                a.snapshot or a.out / "chematic.snap", max_entries=n, max_metadata_bytes=1 << 34)
            rec["load_s"] = time.perf_counter() - t
            rec["index_source"] = "snapshot"
        else:
            db = verified_database_rows(a.out / "db.smi", meta)
            index = chematic.PreparedFingerprintIndex.from_smiles(
                db, fp="rdkit_ecfp4", population_sorted=True, threads=memory_threads)
            del db
            rec["build_s"] = time.perf_counter() - t
            rec["build_threads"] = memory_threads
            rec["failed_rows"] = len(index.failed_indices())
            if rec["failed_rows"]:
                raise ValueError("index rejected rows from the reference dataset")
            rec["index_source"] = "in_memory"
        rec["version"] = chematic.__version__

        def search(smi, thr):
            return [h[0] for h in index.search_threshold(smi, thr, k=n)], None

        def topk(smi, thr):
            return [h[0] for h in index.search_threshold(smi, thr, k=TOPK)]

        def batch(smiles, thr, threads):
            res = index.search_threshold_batch(
                [(s, thr, n) for s in smiles], threads=threads, max_queries=len(smiles),
                max_results_per_query=n, max_total_results=n * len(smiles))
            return [len(r) for r in res]
    elif a.arm == "fpsim2":
        import importlib.metadata
        from FPSim2 import FPSim2Engine
        rec["import_s"] = time.perf_counter() - t_import
        t = time.perf_counter()
        engine = FPSim2Engine(str(a.out / "fpsim2.h5"))
        rec["load_s"] = time.perf_counter() - t
        rec["version"] = importlib.metadata.version("FPSim2")

        def search(smi, thr):
            return [int(i) - 1 for i, _ in engine.similarity(smi, thr, n_workers=1)], None

        def topk(smi, thr):
            return [int(i) - 1 for i, _ in engine.top_k(smi, TOPK, thr, n_workers=1)]

        def batch(smiles, thr, threads):
            return [len(engine.similarity(s, thr, n_workers=threads)) for s in smiles]
    else:
        import numpy as np
        from rdkit import Chem, DataStructs, RDLogger, __version__ as rdkit_version
        from rdkit.Chem import rdFingerprintGenerator
        RDLogger.DisableLog("rdApp.*")
        rec["import_s"] = time.perf_counter() - t_import
        rec["version"] = rdkit_version
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        t = time.perf_counter()
        with open(a.out / "db.smi") as f:
            fps = [gen.GetFingerprint(Chem.MolFromSmiles(line.rstrip("\n"))) for line in f]
        rec["load_s"] = time.perf_counter() - t

        def search(smi, thr):
            scores = np.asarray(DataStructs.BulkTanimotoSimilarity(
                gen.GetFingerprint(Chem.MolFromSmiles(smi)), fps))
            return np.flatnonzero(scores >= thr).tolist(), None

        def topk(smi, thr):
            scores = np.asarray(DataStructs.BulkTanimotoSimilarity(
                gen.GetFingerprint(Chem.MolFromSmiles(smi)), fps))
            best = np.argpartition(-scores, TOPK)[:TOPK] if len(scores) > TOPK else np.arange(len(scores))
            best = best[scores[best] >= thr]
            return best[np.argsort(-scores[best])].tolist()

        batch = None
    t = time.perf_counter()
    search(first, 0.7)
    rec["first_query_ms"] = (time.perf_counter() - t) * 1e3
    rec["cold_first_answer_s"] = time.perf_counter() - PROCESS_START

    # Warm single-thread latency at every threshold.
    rows = []
    for thr in THRESHOLDS:
        for i, q in enumerate(queries):
            t = time.perf_counter()
            ids, _ = search(q["smiles"], thr)
            ms = (time.perf_counter() - t) * 1e3
            rows.append({"i": i, "set": q["set"], "threshold": thr, "ms": ms, "hits": len(ids)})
            del ids
    rec["queries"] = rows

    topk_rows = []
    for i, q in enumerate(queries):
        t = time.perf_counter()
        ids = topk(q["smiles"], TOPK_THRESHOLD)
        ms = (time.perf_counter() - t) * 1e3
        topk_rows.append({"i": i, "set": q["set"], "ms": ms, "hits": len(ids)})

    lanes = []
    if batch is not None and not getattr(a, "skip_batch", False):
        smiles = [q["smiles"] for q in queries]
        for threads in a.threads:
            for thr in THRESHOLDS:
                t = time.perf_counter()
                counts = batch(smiles, thr, threads)
                lanes.append({"threads": threads, "threshold": thr, "queries": len(smiles),
                              "total_s": time.perf_counter() - t, "hits": sum(counts)})
    rec["thread_lanes"] = lanes

    # Peak memory of the search itself: read before the reference data used
    # for grading is opened, the same way for every tool.
    rec["peak_rss_kib"] = peak_rss_kib()

    # Grading repeats the queries so that the reference data is not resident
    # while memory and latency are measured.
    grader = GradeAccumulator(a.out, len(queries), n)
    rec["grading_mode"] = "per-query"
    for thr in THRESHOLDS:
        for i, q in enumerate(queries):
            ids, _ = search(q["smiles"], thr)
            grader.add(i, thr, ids)
            del ids
    wrong = 0
    for i, q in enumerate(queries):
        ids = topk(q["smiles"], TOPK_THRESHOLD)
        wrong += not grader.topk_is_exact(i, TOPK_THRESHOLD, TOPK, ids)
    rec["topk"] = {"k": TOPK, "threshold": TOPK_THRESHOLD, "queries": topk_rows,
                   "queries_differing": wrong}
    rec["exactness"] = grader.result
    grader.close()
    print(json.dumps(rec, allow_nan=False))


class GradeAccumulator:
    """Grade one hit list at a time without retaining other queries' hits."""
    def __init__(self, out, query_count, n):
        import numpy as np
        self.n = n
        self.pop = np.load(out / "ref" / "pop.npy", mmap_mode="r")
        self.qpop = json.loads((out / "ref" / "query_pop.json").read_text())
        if len(self.pop) != n or len(self.qpop) != query_count:
            raise ValueError("reference dimensions differ from the dataset")
        self.intersections = [np.load(out / "ref" / f"q{i}.npy", mmap_mode="r")
                              for i in range(query_count)]
        if any(len(c) != n for c in self.intersections):
            raise ValueError("reference dimensions differ from the dataset")
        self.result = {str(t): {"missing": 0, "extra": 0, "duplicates": 0, "invalid_ids": 0,
                                "queries_differing": 0, "boundary_rows": 0} for t in THRESHOLDS}

    def topk_is_exact(self, query_index, threshold, k, hits):
        """Whether ``hits`` carry the k best exact scores (ties in any order)."""
        import numpy as np
        c = self.intersections[query_index]
        mask = expected_mask(c, self.pop, self.qpop[query_index], threshold)
        union = self.pop.astype(np.int64) + self.qpop[query_index] - c.astype(np.int64)
        score = np.where(mask, c / np.maximum(union, 1), -1.0)
        count = min(k, int(mask.sum()))
        ids = np.asarray(hits, dtype=np.int64)
        if len(ids) != count or len(np.unique(ids)) != count:
            return False
        if not count:
            return True
        if ((ids < 0) | (ids >= self.n)).any() or not mask[ids].all():
            return False
        best = np.sort(np.partition(score, -count)[-count:])
        return bool(np.array_equal(np.sort(score[ids]), best))

    def close(self):
        for mapping in [self.pop, *self.intersections]:
            mapping._mmap.close()

    def add(self, query_index, threshold, hits):
        import numpy as np
        c = self.intersections[query_index]
        mask = expected_mask(c, self.pop, self.qpop[query_index], threshold)
        got = np.zeros(self.n, dtype=bool)
        ids = np.asarray(hits, dtype=np.int64)
        valid = ids[(ids >= 0) & (ids < self.n)]
        invalid = len(ids) - len(valid)
        unique = np.unique(valid)
        duplicates = len(valid) - len(unique)
        got[unique] = True
        missing = int((mask & ~got).sum())
        extra = int((got & ~mask).sum())
        dtype = _score_dtype(c, self.pop, self.qpop[query_index], threshold)
        intersection = c.astype(dtype)
        union = self.pop.astype(dtype) + self.qpop[query_index] - intersection
        boundary = int(((intersection * 100) == round(threshold * 100) * union).sum())
        r = self.result[str(threshold)]
        r["missing"] += missing
        r["extra"] += extra
        r["duplicates"] += duplicates
        r["invalid_ids"] += invalid
        r["queries_differing"] += bool(missing or extra or duplicates or invalid)
        r["boundary_rows"] += boundary


def grade(out, queries, n, hits_by):
    """Missing/extra hit IDs per threshold against the integer referee."""
    grader = GradeAccumulator(out, len(queries), n)
    try:
        for i in range(len(queries)):
            for threshold in THRESHOLDS:
                grader.add(i, threshold, hits_by[(i, threshold)])
        return grader.result
    finally:
        grader.close()


def drop_caches():
    if sys.platform != "linux":
        return False
    res = subprocess.run(["sudo", "-n", "sh", "-c", "sync; echo 3 > /proc/sys/vm/drop_caches"],
                         capture_output=True)
    return res.returncode == 0


def run(a):
    out = []
    arms = [arm for arm in ARMS if arm in a.arms]
    for block in range(a.blocks):
        order = arms[block % len(arms):] + arms[: block % len(arms)]
        for arm in order:
            if arm == "rdkit" and block >= a.rdkit_blocks:
                continue
            cold = drop_caches()
            command = [sys.executable, __file__, "worker", "--out", str(a.out), "--arm", arm,
                       "--block", str(block), "--threads", *map(str, a.threads)]
            if a.skip_batch:
                command.append("--skip-batch")
            res = subprocess.run(command,
                                 check=True, capture_output=True, text=True)
            rec = json.loads(res.stdout.strip().splitlines()[-1])
            rec["page_cache_dropped"] = cold
            out.append(rec)
            ex = sum(v["missing"] + v["extra"] + v["duplicates"] + v["invalid_ids"]
                     for v in rec["exactness"].values())
            print(f"block {block} {arm}: startup-to-first {rec['cold_first_answer_s']:.2f}s load {rec['load_s']:.2f}s "
                  f"first {rec['first_query_ms']:.1f}ms rss {rec['peak_rss_kib'] / 1048576:.2f}GiB "
                  f"diff-vs-exact {ex}", flush=True)
    (a.out / "raw.json").write_text(json.dumps(out, allow_nan=False))


def pct(v, q):
    v = sorted(v)
    return v[max(0, math.ceil(len(v) * q / 100) - 1)]


def report(a):
    raw = json.loads((a.out / "raw.json").read_text())
    queries, meta = load_dataset(a.out)
    builds = {arm: json.loads((a.out / f"build-{arm}.json").read_text())
              for arm in ("chematic", "fpsim2") if (a.out / f"build-{arm}.json").exists()}
    summary = {"rows": meta["db_rows"], "queries": len(queries), "thresholds": THRESHOLDS,
               "db_sha256": meta["db_sha256"], "builds": builds, "arms": {}}
    for arm in ARMS:
        recs = [r for r in raw if r["arm"] == arm]
        if not recs:
            continue
        s = {"version": recs[0]["version"], "blocks": len(recs), "host": recs[0]["host"],
             "page_cache_dropped": all(r["page_cache_dropped"] for r in recs),
             "cold_first_answer_s": statistics.median(r["cold_first_answer_s"] for r in recs),
             "load_s": statistics.median(r["load_s"] for r in recs),
             "first_query_ms": statistics.median(r["first_query_ms"] for r in recs),
             "peak_rss_gib": statistics.median(r["peak_rss_kib"] for r in recs) / 1048576,
             "latency_ms": {}, "thread_lanes_s": {}, "exactness": recs[0]["exactness"]}
        for thr in THRESHOLDS:
            ms = [q["ms"] for r in recs for q in r["queries"] if q["threshold"] == thr]
            hits = [q["hits"] for r in recs for q in r["queries"] if q["threshold"] == thr]
            s["latency_ms"][str(thr)] = {"median": statistics.median(ms), "p95": pct(ms, 95),
                                         "median_hits": statistics.median(hits)}
        for lane in {(x["threads"], x["threshold"]) for r in recs for x in r["thread_lanes"]}:
            v = [x["total_s"] for r in recs for x in r["thread_lanes"] if (x["threads"], x["threshold"]) == lane]
            s["thread_lanes_s"][f"{lane[0]}t@{lane[1]}"] = statistics.median(v)
        ms = [q["ms"] for r in recs for q in r["topk"]["queries"]]
        s["topk"] = {"k": recs[0]["topk"]["k"], "threshold": recs[0]["topk"]["threshold"],
                     "median_ms": statistics.median(ms), "p95_ms": pct(ms, 95),
                     "queries_differing": max(r["topk"]["queries_differing"] for r in recs)}
        if any(r["exactness"] != s["exactness"] for r in recs):
            raise ValueError(f"{arm}: hit lists changed between blocks")
        summary["arms"][arm] = s
    (a.out / "summary.json").write_text(json.dumps(summary, indent=1, allow_nan=False))
    print(f"### {meta['db_rows']:,} rows, {len(queries)} queries\n")
    print("| Arm | Version | Index build s | Index file MB | First answer s | Peak RSS GiB | "
          + " | ".join(f"{t} med/p95 ms" for t in THRESHOLDS) + " | Hit-ID diffs vs exact |")
    print("|---|---|---:|---:|---:|---:|" + "---:|" * len(THRESHOLDS) + "---:|")
    for arm, s in summary["arms"].items():
        b = builds.get(arm, {})
        lat = " | ".join(f"{s['latency_ms'][str(t)]['median']:.2f} / {s['latency_ms'][str(t)]['p95']:.2f}"
                         for t in THRESHOLDS)
        diffs = sum(v["missing"] + v["extra"] + v.get("duplicates", 0)
                    + v.get("invalid_ids", 0) for v in s["exactness"].values())
        print(f"| {arm} | {s['version']} | {b.get('build_s', s['load_s']):.1f} | "
              f"{b.get('file_bytes', 0) / 1e6:.0f} | {s['cold_first_answer_s']:.2f} | {s['peak_rss_gib']:.2f} | "
              f"{lat} | {diffs} |")
    print(f"\nTop-{TOPK} at {TOPK_THRESHOLD} (one thread, ms):\n")
    print("| Arm | Median | p95 | Queries differing from exact |")
    print("|---|---:|---:|---:|")
    for arm, s in summary["arms"].items():
        top = s["topk"]
        print(f"| {arm} | {top['median_ms']:.2f} | {top['p95_ms']:.2f} | {top['queries_differing']} |")
    print("\nTotal seconds for all queries (threads x threshold):\n")
    lanes = sorted({k for s in summary["arms"].values() for k in s["thread_lanes_s"]},
                   key=lambda k: (int(k.split("t@")[0]), float(k.split("@")[1])))
    print("| Lane | " + " | ".join(a for a, s in summary["arms"].items() if s["thread_lanes_s"]) + " |")
    print("|---|" + "---:|" * sum(1 for s in summary["arms"].values() if s["thread_lanes_s"]))
    for k in lanes:
        print(f"| {k} | " + " | ".join(f"{s['thread_lanes_s'].get(k, float('nan')):.3f}"
                                       for s in summary["arms"].values() if s["thread_lanes_s"]) + " |")
    print("\nMedian hits per query: " + ", ".join(
        f"{t}: {summary['arms']['chematic']['latency_ms'][str(t)]['median_hits']:g}" for t in THRESHOLDS
        if "chematic" in summary["arms"]))
    print("\nExact-referee differences (missing/extra per threshold):\n")
    for arm, s in summary["arms"].items():
        print(f"- {arm}: " + ", ".join(f"{t}: {v['missing']}/{v['extra']}" for t, v in s["exactness"].items()))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    pf = sub.add_parser("preflight", help="check an explicit disk budget without writing artifacts")
    pf.add_argument("--required-gib", type=int, required=True,
                    help="budget for all outputs and temporary files")
    pf.add_argument("--reserve-gib", type=int, default=2,
                    help="free space to leave unused (default: 2 GiB)")
    pp = sub.add_parser("prepare")
    pp.add_argument("--smiles", type=Path, required=True)
    pp.add_argument("--rows", type=int, required=True)
    pp.add_argument("--queries", type=int, default=20)
    pp.add_argument("--query-start-line", type=int, required=True)
    pp.add_argument("--query-stride", type=int, default=1000)
    pp.add_argument("--workers", type=int, default=os.cpu_count())
    pp.add_argument("--omit-fingerprints", action="store_true", help="do not write the 256-byte-per-row reference matrix")
    pp.add_argument("--single-pass", action="store_true", help="read the input once, including outside queries")
    pp.add_argument("--reserve-gib", type=int, default=2,
                    help="minimum free disk space to retain during preparation (default: 2 GiB)")
    pb = sub.add_parser("build")
    pb.add_argument("--arm", choices=("chematic", "fpsim2"), required=True)
    pb.add_argument("--build-threads", type=int, default=os.cpu_count(), help="chematic index builder threads")
    pb.add_argument("--portable", action="store_true", help="save opt-in portable chematic snapshot")
    pw = sub.add_parser("worker")
    pw.add_argument("--arm", choices=ARMS, required=True)
    pw.add_argument("--snapshot", type=Path, help="optional chematic snapshot path")
    pw.add_argument("--build-in-memory", type=int, metavar="THREADS",
                    help="build the chematic index in memory, without writing a snapshot")
    pw.add_argument("--block", type=int, default=0)
    pw.add_argument("--threads", type=int, nargs="+", default=[1])
    pw.add_argument("--skip-batch", action="store_true", help="omit high-memory batch lanes")
    pr = sub.add_parser("run")
    pr.add_argument("--blocks", type=int, default=2)
    pr.add_argument("--rdkit-blocks", type=int, default=1)
    pr.add_argument("--arms", nargs="+", default=list(ARMS))
    pr.add_argument("--threads", type=int, nargs="+", default=[1, 2, 4])
    pr.add_argument("--skip-batch", action="store_true", help="omit high-memory batch lanes")
    sub.add_parser("referee")
    ps = sub.add_parser("referee-stream")
    ps.add_argument("--chunk-size", type=int, default=20000)
    ps.add_argument("--compact", action="store_true", help="store intersections in eight bits when the query population permits")
    sub.add_parser("report")
    for s in sub.choices.values():
        s.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    {"preflight": preflight, "prepare": prepare, "referee": referee, "referee-stream": referee_stream, "build": build, "worker": worker,
     "run": run, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()
