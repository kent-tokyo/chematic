#!/usr/bin/env python3
"""Compare conformer arms with a deadline after both libraries are imported.

Each molecule/arm has its own subprocess so a timed-out native call can be
terminated. The deadline starts after the child has imported both libraries,
run a one-candidate ethanol warm-up with each, and signalled readiness. It
includes request transfer, SMILES parsing,
embedding, optimization, pruning and response serialization, but not process
startup, library imports or parent-side crystal-pose scoring.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import selectors
import subprocess
import sys
import tempfile
import time

import bench_3d_pdb_recent as bench

ARMS = ("rdkit-v3-postmin10", "chematic-compact10")


def read_line_until(stream, deadline):
    """Read a newline-terminated frame, respecting an absolute wall deadline."""
    data = bytearray()
    with selectors.DefaultSelector() as selector:
        selector.register(stream, selectors.EVENT_READ)
        while True:
            remaining = deadline - time.monotonic()
            if remaining <= 0 or not selector.select(remaining):
                raise TimeoutError("worker deadline expired")
            chunk = os.read(stream.fileno(), 65536)
            if not chunk:
                raise EOFError("worker exited before completing a frame")
            data.extend(chunk)
            if data.endswith(b"\n"):
                return bytes(data)


def serve():
    import chematic  # noqa: F401 - preload both implementations
    import rdkit  # noqa: F401
    from rdkit import Chem, RDLogger  # noqa: F401
    from rdkit.Chem import AllChem, rdMolAlign  # noqa: F401
    RDLogger.DisableLog("rdApp.*")
    for arm in ARMS:
        warm = bench.worker(arm, "CCO", 1, 42, optimized_only=True)
        if not warm["optimized"]:
            raise RuntimeError(f"warm-up failed: {arm}")
    print("ready", flush=True)
    request = json.loads(sys.stdin.buffer.readline())
    try:
        result = bench.worker(request["arm"], request["smiles"], request["confs"], request["seed"],
                              optimized_only=True)
        result["outcome"] = "ok" if result["optimized"] else "embedding_failed"
    except Exception as error:
        result = {"outcome": "error", "error": f"{type(error).__name__}: {error}"}
    print(json.dumps(result, allow_nan=False), flush=True)


def run_worker(request, deadline_s, startup_timeout=30):
    env = os.environ.copy()
    env["RAYON_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    with tempfile.TemporaryFile() as errors:
        process = subprocess.Popen([sys.executable, "-s", __file__, "--worker"],
                                   stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                   stderr=errors, env=env)
        try:
            try:
                ready = read_line_until(process.stdout, time.monotonic() + startup_timeout)
            except (TimeoutError, EOFError) as error:
                return {"outcome": "startup_error", "error": str(error)}
            if ready != b"ready\n":
                return {"outcome": "startup_error", "error": f"unexpected frame: {ready[:200]!r}"}
            start = time.monotonic()
            process.stdin.write(json.dumps(request).encode() + b"\n")
            process.stdin.flush()
            try:
                raw = read_line_until(process.stdout, start + deadline_s)
            except TimeoutError:
                return {"outcome": "timeout", "wall_s": time.monotonic() - start}
            except EOFError as error:
                return {"outcome": "error", "error": str(error)}
            elapsed = time.monotonic() - start
            if elapsed > deadline_s:
                return {"outcome": "timeout", "wall_s": elapsed}
            out = json.loads(raw)
            out["wall_s"] = elapsed
            return out
        finally:
            if process.poll() is None:
                process.kill()
            process.communicate()


def main():
    if sys.argv[1:] == ["--worker"]:
        serve()
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sdf", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--deadline", type=float, default=1.0)
    parser.add_argument("--confs", type=int, default=50)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.deadline <= 0 or args.confs <= 0:
        parser.error("deadline and candidate count must be positive")
    from rdkit import Chem, RDLogger, rdBase
    import chematic
    RDLogger.DisableLog("rdApp.*")
    refs = list(Chem.SDMolSupplier(str(args.sdf)))
    if not refs or any(m is None for m in refs):
        parser.error("empty or unreadable SDF")
    rows = []
    for index, ref in enumerate(refs):
        row = {"name": ref.GetProp("_Name"), "smiles": ref.GetProp("smiles"), "arms": {}}
        order = ARMS if index % 2 == 0 else ARMS[::-1]
        for arm in order:
            out = run_worker({"arm": arm, "smiles": row["smiles"], "confs": args.confs,
                              "seed": args.seed}, args.deadline)
            if out["outcome"] == "ok":
                out.update(bench.score(ref, row["smiles"], out))
            out.pop("embedded", None)
            out.pop("optimized", None)
            row["arms"][arm] = out
        rows.append(row)
        print(index, row["name"], {a: row["arms"][a]["outcome"] for a in ARMS},
              file=sys.stderr, flush=True)
    result = {"sdf_sha256": hashlib.sha256(args.sdf.read_bytes()).hexdigest(),
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "benchmark_sha256": hashlib.sha256(Path(bench.__file__).read_bytes()).hexdigest(),
              "python": sys.version, "platform": platform.platform(),
              "rdkit": rdBase.rdkitVersion, "chematic": chematic.__version__,
              "rdkit_extension_sha256": hashlib.sha256(Path(rdBase.__file__).read_bytes()).hexdigest(),
              "chematic_extension_sha256": hashlib.sha256(Path(chematic.chematic.__file__).read_bytes()).hexdigest(),
              "deadline_s": args.deadline, "confs": args.confs, "seed": args.seed,
              "rows": rows}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
