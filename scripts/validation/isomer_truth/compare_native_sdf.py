#!/usr/bin/env python3
"""Compare two native MOL readers against the toolkit-free referee.

Each SDF record is graded in an isolated, time-limited process. Results marked
excluded, timeout, or failed are not successful chemical evaluations. The
input corpus is not assumed to be an independent holdout. The native probes
must accept a MOL block on stdin and emit one SMILES on stdout.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import signal
from pathlib import Path
import subprocess
import sys


def grade_record(block, baseline, candidate, timeout):
    from referee import identity, molfile, smiles

    result = {}
    try:
        truth = molfile.parse(block)
        if truth.flags:
            return {"excluded": str(truth.flags)}
    except Exception as exc:  # Unsupported inputs are retained in the report.
        return {"excluded": f"{type(exc).__name__}: {str(exc)[:160]}"}
    for name, executable in (("baseline", baseline), ("candidate", candidate)):
        try:
            process = subprocess.run([executable], input=block, text=True,
                                     capture_output=True, timeout=timeout)
            if process.returncode:
                result[name] = {"outcome": "failed", "error": process.stderr[:200]}
            else:
                result[name] = identity.grade(truth, smiles.parse(process.stdout.strip()))
        except subprocess.TimeoutExpired:
            result[name] = {"outcome": "timeout"}
        except Exception as exc:
            result[name] = {"outcome": "failed", "error": f"{type(exc).__name__}: {str(exc)[:160]}"}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--corpus", type=Path)
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--timeout", type=float, default=30)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if os.name != "posix":
        parser.error("this tool requires POSIX process groups for timeout cleanup")
    if args.timeout <= 0 or (args.limit is not None and args.limit <= 0):
        parser.error("timeout and limit must be positive")
    if args.worker:
        print(json.dumps(grade_record(sys.stdin.read(), args.baseline, args.candidate, args.timeout)))
        return
    if args.corpus is None or args.output is None:
        parser.error("--corpus and --output are required")
    raw = args.corpus.read_bytes()
    records = raw.decode("utf-8").split("$$$$")
    with args.output.open("x", encoding="utf-8") as output:
        output.write(json.dumps({"input_sha256": hashlib.sha256(raw).hexdigest(),
                                 "input_path": str(args.corpus), "timeout_seconds": args.timeout}) + "\n")
        index = 0
        for part, record in enumerate(records):
            # The delimiter's newline is not part of the next molfile; any
            # further blank line can be its deliberately empty title.
            if part > 0:
                if record.startswith("\r\n"):
                    record = record[2:]
                elif record.startswith("\n"):
                    record = record[1:]
            if not record.strip():
                continue
            if args.limit is not None and index >= args.limit:
                break
            row = {"index": index, "name": record.splitlines()[0]}
            index += 1
            if "M  END" not in record:
                row["excluded"] = "missing M  END"
            else:
                block = record.split("M  END", 1)[0] + "M  END\n"
                command = [sys.executable, __file__, "--worker", "--baseline", args.baseline,
                           "--candidate", args.candidate, "--timeout", str(args.timeout)]
                try:
                    child = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                             stderr=subprocess.PIPE, text=True,
                                             start_new_session=(os.name == "posix"))
                    try:
                        stdout, stderr = child.communicate(block, timeout=args.timeout)
                    except subprocess.TimeoutExpired:
                        # The worker can itself be waiting on a native converter.
                        # Terminate the whole process group rather than orphan it.
                        if os.name == "posix":
                            try:
                                os.killpg(child.pid, signal.SIGKILL)
                            except ProcessLookupError:
                                pass
                        else:
                            child.kill()
                        child.communicate()
                        row["status"] = "timeout"
                    else:
                        if child.returncode:
                            row["status"] = "worker_error"
                            row["error"] = stderr[:160]
                        else:
                            row.update(json.loads(stdout))
                except (ValueError, OSError) as exc:
                    row["status"] = "worker_error"
                    row["error"] = f"{type(exc).__name__}: {str(exc)[:120]}"
            output.write(json.dumps(row) + "\n")
            output.flush()


if __name__ == "__main__":
    main()
