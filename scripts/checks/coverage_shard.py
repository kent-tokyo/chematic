#!/usr/bin/env python3
"""Run one deterministic slice of the instrumented Rust test binaries.

Every coverage shard builds the identical set of test binaries (same cargo
flags), then executes only its own slice. Because each shard's report is built
from the same binaries, summing per-line hits across shards (see
merge_lcov.py) reproduces the single-run coverage report exactly.

Run under `cargo llvm-cov show-env` so the build is instrumented:

    source <(cargo llvm-cov show-env --export-prefix)
    python3 scripts/checks/coverage_shard.py --shards 4 --shard 1 -- <cargo test flags>
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Iterable


def test_executables(messages: Iterable[str]) -> list[dict[str, str]]:
    """Return the test binaries from `cargo test --no-run --message-format=json`."""
    found: dict[str, dict[str, str]] = {}
    for raw in messages:
        raw = raw.strip()
        if not raw.startswith("{"):
            continue
        message: dict[str, Any] = json.loads(raw)
        if message.get("reason") != "compiler-artifact":
            continue
        executable = message.get("executable")
        if not executable or not message.get("profile", {}).get("test"):
            continue
        found[executable] = {
            "executable": executable,
            "manifest_path": message["manifest_path"],
            "name": f"{message['package_id']}::{message['target']['name']}",
            "target": message["target"]["name"],
        }
    return sorted(found.values(), key=lambda entry: entry["name"])


WEIGHTS = Path(__file__).with_name("coverage_shard_weights.json")


def weight_key(binary: dict[str, str]) -> str:
    """`<package dir>::<target>`, the key used in coverage_shard_weights.json."""
    return f"{Path(binary['manifest_path']).parent.name}::{binary['target']}"


def load_weights(path: Path = WEIGHTS) -> dict[str, float]:
    if not path.exists():
        return {}
    data = json.loads(path.read_text())
    return {key: float(value) for key, value in data.items() if not key.startswith("_")}


def assign(
    binaries: list[dict[str, str]],
    shard_count: int,
    shard: int,
    weights: dict[str, float] | None = None,
) -> list[dict[str, str]]:
    """Greedy longest-first split by measured runtime; shard is 1-based.

    Every shard computes the same split from the same binary list, so the
    shards still partition the binaries exactly. Unlisted binaries weigh 1.
    """
    if shard_count < 1 or not 1 <= shard <= shard_count:
        raise ValueError("shard must be in 1..shard_count")
    weights = weights or {}
    order = sorted(binaries, key=lambda entry: (-weights.get(weight_key(entry), 1.0), entry["name"]))
    loads = [0.0] * shard_count
    owner: dict[str, int] = {}
    for entry in order:
        target = min(range(shard_count), key=lambda index: (loads[index], index))
        loads[target] += weights.get(weight_key(entry), 1.0)
        owner[entry["executable"]] = target
    return [entry for entry in binaries if owner[entry["executable"]] == shard - 1]


# Binaries whose tests run in several single-threaded processes. Coverage
# counters are plain shared memory, so rayon threads of one process keep
# stealing each other's cache lines: one chematic-3d ensemble test took 77 s
# (295 s of CPU) on four threads and 46 s on one. Separate processes keep
# separate counters, and each writes its own profile, so no line is lost.
ISOLATED = {"chematic-3d::chematic_3d", "chematic-3d::public_api_stress", "chematic-3d::all"}
BATCHES_PER_WORKER = 12


def test_names(listing: str) -> list[str]:
    """Test names from `<binary> --list --format terse`."""
    return [line.removesuffix(": test") for line in listing.splitlines() if line.endswith(": test")]


def batches(names: list[str], count: int) -> list[list[str]]:
    """Deal names out round-robin, so slow neighbours land in different batches."""
    return [part for part in (names[index::count] for index in range(count)) if part]


def run_isolated(binary: dict[str, str], package_dir: str, env: dict[str, str]) -> int:
    executable = binary["executable"]
    listing = subprocess.run(
        [executable, "--list", "--format", "terse"],
        cwd=package_dir, env=env, check=True, stdout=subprocess.PIPE, text=True,
    ).stdout
    names = test_names(listing)
    if not names:
        print("no tests listed", file=sys.stderr)
        return 1
    workers = os.cpu_count() or 1
    env = dict(env, RAYON_NUM_THREADS="1")

    def run_batch(batch: list[str]) -> tuple[int, str]:
        done = subprocess.run(
            [executable, "--test-threads=1", "--exact", *batch],
            cwd=package_dir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, errors="replace",
        )
        # A filter that matches fewer tests than it names would lose coverage.
        if done.returncode == 0 and f"running {len(batch)} test" not in done.stdout:
            return 1, f"expected {len(batch)} tests\n{done.stdout}"
        return done.returncode, done.stdout

    status = 0
    with ThreadPoolExecutor(workers) as pool:
        for code, output in pool.map(run_batch, batches(names, workers * BATCHES_PER_WORKER)):
            print(output, end="", flush=True)
            status = status or code
    print(f"{len(names)} tests in {workers} single-threaded processes at a time", flush=True)
    return status


def run(binary: dict[str, str]) -> int:
    # Match `cargo test`: run from the package root with its manifest dir set.
    package_dir = str(Path(binary["manifest_path"]).parent)
    env = dict(os.environ, CARGO_MANIFEST_DIR=package_dir)
    print(f"::group::{binary['name']}", flush=True)
    started = time.monotonic()
    if weight_key(binary) in ISOLATED:
        status = run_isolated(binary, package_dir, env)
    else:
        status = subprocess.run([binary["executable"]], cwd=package_dir, env=env).returncode
    print("::endgroup::", flush=True)
    seconds = time.monotonic() - started
    if seconds >= 5:
        # The numbers to copy into coverage_shard_weights.json.
        print(f"{seconds:.0f} s  {weight_key(binary)}", flush=True)
    return status


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--shards", type=int, required=True)
    parser.add_argument("--shard", type=int, required=True, help="1-based shard index")
    parser.add_argument("cargo_args", nargs=argparse.REMAINDER, help="flags after -- go to cargo test")
    args = parser.parse_args(argv)
    cargo_args = [arg for arg in args.cargo_args if arg != "--"]

    build = subprocess.run(
        ["cargo", "test", "--no-run", "--message-format=json", *cargo_args],
        check=True, stdout=subprocess.PIPE, text=True,
    )
    binaries = test_executables(build.stdout.splitlines())
    mine = assign(binaries, args.shards, args.shard, load_weights())
    print(f"shard {args.shard}/{args.shards}: {len(mine)} of {len(binaries)} test binaries", flush=True)

    failed = [binary["name"] for binary in mine if run(binary) != 0]
    if failed:
        print("failed test binaries:\n  " + "\n  ".join(failed), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
