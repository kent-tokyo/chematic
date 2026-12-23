#!/usr/bin/env python3
"""Run every Rust integration test across a small, deterministic CI matrix.

Cargo metadata discovers integration-test targets, so a new test target does not
need a parallel workflow edit. Packages are assigned as units to reuse builds.

Crates with many test files link them all into one `tests/all.rs` binary
(`autotests = false`), so a new file also needs a `mod` line there;
`unregistered_tests` rejects a file that nothing would run.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path
from typing import Any


# Approximate seconds each package's integration tests take to run (4 cores),
# used to balance the shards. Unlisted packages weigh DEFAULT_PACKAGE_SECONDS. Refresh
# when one shard runs much longer than the others.
CI_PACKAGE_SECONDS: dict[str, int] = {
    "chematic-3d": 104,
    "chematic-chem": 80,
    "chematic-fp": 66,
    "chematic-smiles": 54,
    "chematic-inchi": 35,
    "chematic-smarts": 29,
    "chematic-mol": 28,
    "chematic-ff": 11,
}
DEFAULT_PACKAGE_SECONDS = 5


def assign_packages(metadata: dict[str, Any], shard_count: int) -> list[list[str]]:
    if shard_count < 1:
        raise ValueError("shard count must be positive")
    members = set(metadata["workspace_members"])
    packages = []
    for package in metadata["packages"]:
        if package["id"] not in members:
            continue
        if any("test" in target["kind"] for target in package["targets"]):
            name = package["name"]
            packages.append((name, CI_PACKAGE_SECONDS.get(name, DEFAULT_PACKAGE_SECONDS)))
    packages.sort(key=lambda entry: (-entry[1], entry[0]))
    if len(packages) < shard_count:
        raise ValueError("more shards than packages with integration tests")

    shards: list[list[str]] = [[] for _ in range(shard_count)]
    weights = [0] * shard_count
    for name, seconds in packages:
        shard = min(range(shard_count), key=lambda index: (weights[index], index))
        shards[shard].append(name)
        weights[shard] += seconds
    return shards


def test_target_names(metadata: dict[str, Any], packages: list[str]) -> list[str]:
    """Names to pass as `--test` for the integration targets of these packages.

    `--tests` would also run every lib unit test a second time (the `Test` job
    already runs them), and `--test '*'` fails on a target whose
    `required-features` are off, so those are left to their explicit runs.
    """
    names, gated = set(), set()
    for package in metadata["packages"]:
        if package["name"] not in packages:
            continue
        for target in package["targets"]:
            if "test" in target["kind"]:
                (gated if target.get("required-features") else names).add(target["name"])
    if names & gated:
        raise ValueError(f"test target name is both gated and ungated: {sorted(names & gated)}")
    return sorted(names)


def unregistered_tests(metadata: dict[str, Any]) -> list[str]:
    """`tests/*.rs` files of an `all.rs` crate that no test target would run."""
    members = set(metadata["workspace_members"])
    missing = []
    for package in metadata["packages"]:
        if package["id"] not in members:
            continue
        tests = Path(package["manifest_path"]).parent / "tests"
        aggregate = tests / "all.rs"
        if not aggregate.is_file():
            continue
        sources = {
            Path(target["src_path"]).resolve()
            for target in package["targets"]
            if "test" in target["kind"]
        }
        included = set(re.findall(
            r'^#\[path = "([^"/]+\.rs)"\]\r?\nmod \w+;', aggregate.read_text(), re.M
        ))
        for path in sorted(tests.glob("*.rs")):
            if path.name not in included and path.resolve() not in sources:
                missing.append(f"{package['name']}/tests/{path.name}")
    return missing


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", type=int, default=4)
    parser.add_argument("--shard", type=int)
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()
    if args.run and args.shard is None:
        parser.error("--run requires --shard")
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--no-deps", "--format-version", "1"], text=True
    ))
    missing = unregistered_tests(metadata)
    if missing:
        parser.exit(1, "add these to tests/all.rs or a [[test]] target:\n  "
                    + "\n  ".join(missing) + "\n")
    shards = assign_packages(metadata, args.shards)
    if args.shard is not None and not 0 <= args.shard < args.shards:
        parser.error("--shard is outside the matrix")
    for index, packages in enumerate(shards):
        print(f"shard {index}: {', '.join(packages)}", flush=True)
    if not args.run:
        return
    packages = shards[args.shard]
    # `--bins` runs the CLI and MCP binary tests, which no other job runs.
    command = ["cargo", "test", "--locked", "--quiet", "--bins"]
    for package in packages:
        command.extend(["-p", package])
    for name in test_target_names(metadata, packages):
        command.extend(["--test", name])
    subprocess.run(command, check=True)
    if "chematic-crystal" in packages:
        subprocess.run([
            "cargo", "test", "--locked", "-p", "chematic-crystal",
            "--test", "serde_roundtrip", "--features", "serde", "--quiet",
        ], check=True)
    if "chematic" in packages:
        # Skipped above: the facade has no default features.
        subprocess.run([
            "cargo", "test", "--locked", "-p", "chematic", "--features", "full",
            "--test", "downstream_patterns", "--quiet",
        ], check=True)


if __name__ == "__main__":
    main()
