#!/usr/bin/env python3
"""Check release wheel completeness and PyPI hashes for the exact build."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import tarfile
import time
import urllib.request
import zipfile
from pathlib import Path

# CPython 3.14 wheels are published from 1.3.4; earlier releases stop at 3.13.
# CPython 3.15 wheels are published from 1.3.18.
PYTHONS = ("39", "310", "311", "312", "313", "314", "315")
PYTHONS_BEFORE_1_3_4 = PYTHONS[:-2]
PLATFORMS = ("linux-x86_64", "linux-aarch64", "macos-x86_64", "macos-arm64", "windows-amd64")
# Linux riscv64 wheels are published from 1.3.16, for CPython 3.12 and later.
RISCV64_PYTHONS = ("312", "313", "314", "315")
RISCV64_PLATFORM = "linux-riscv64"
ATTESTATION_SUFFIX = ".publish.attestation"
LICENSES = Path(__file__).resolve().parents[2] / "crates/chematic-py/licenses"


def platform_for(tag: str) -> str:
    linux_tags = tag.split(".")
    for arch in ("x86_64", "aarch64", "riscv64"):
        if all(
            re.fullmatch(rf"manylinux(?:_[0-9]+_[0-9]+|2014)_{arch}", item)
            for item in linux_tags
        ):
            return f"linux-{arch}"
    if tag.startswith("macosx_") and tag.endswith("_x86_64"):
        return "macos-x86_64"
    if tag.startswith("macosx_") and tag.endswith("_arm64"):
        return "macos-arm64"
    if tag == "win_amd64":
        return "windows-amd64"
    raise ValueError(f"unexpected wheel platform: {tag}")


def expected_targets(version: str) -> set[tuple[str, str]]:
    """The (Python, platform) wheels that a release of this version publishes."""
    parts = tuple(int(part) for part in version.split("."))
    if len(parts) != 3:
        raise ValueError(f"unsupported release version: {version}")
    if parts >= (1, 3, 18):
        pythons = PYTHONS
    else:
        pythons = PYTHONS[:-1] if parts >= (1, 3, 4) else PYTHONS_BEFORE_1_3_4
    targets = {(python, platform) for python in pythons for platform in PLATFORMS}
    if parts >= (1, 3, 16):
        targets |= {(python, RISCV64_PLATFORM) for python in RISCV64_PYTHONS if python in pythons}
    return targets


def check_layout(names: set[str], version: str) -> None:
    sdist = f"chematic-{version}.tar.gz"
    if sdist not in names:
        raise ValueError(f"missing sdist: {sdist}")
    pattern = re.compile(rf"chematic-{re.escape(version)}-cp(39|310|311|312|313|314|315)-cp\1-(.+)\.whl\Z")
    found = set()
    for name in names - {sdist}:
        match = pattern.fullmatch(name)
        if not match:
            raise ValueError(f"unexpected distribution: {name}")
        key = (match.group(1), platform_for(match.group(2)))
        if key in found:
            raise ValueError(f"duplicate wheel target: {key}")
        found.add(key)
    expected = expected_targets(version)
    if found != expected:
        raise ValueError(f"wheel matrix missing={sorted(expected - found)} extra={sorted(found - expected)}")


def check_licenses(directory: Path, version: str) -> None:
    """Every distribution carries the license texts and third-party notices."""
    if tuple(int(part) for part in version.split(".")) < (1, 3, 17):
        return
    expected = {path.name for path in LICENSES.iterdir()}
    for path in sorted(directory.iterdir()):
        if path.name.endswith(".whl"):
            with zipfile.ZipFile(path) as archive:
                names = archive.namelist()
        elif path.name.endswith(".tar.gz"):
            with tarfile.open(path) as archive:
                names = archive.getnames()
        else:
            continue
        found = {name.rsplit("/", 1)[1] for name in names if "licenses/" in name}
        if missing := expected - found:
            raise ValueError(f"{path.name} lacks license files: {sorted(missing)}")


def local_hashes(directory: Path) -> dict[str, str]:
    files = {path.name: path for path in directory.iterdir() if path.is_file()}
    distributions = {
        name: path for name, path in files.items() if name.endswith((".whl", ".tar.gz"))
    }
    attestations = {name for name in files if name.endswith(ATTESTATION_SUFFIX)}
    unexpected = set(files) - set(distributions) - attestations
    if unexpected:
        raise ValueError(f"unexpected release files: {sorted(unexpected)}")
    orphaned = {
        name for name in attestations if name.removesuffix(ATTESTATION_SUFFIX) not in distributions
    }
    if orphaned:
        raise ValueError(f"orphaned publish attestations: {sorted(orphaned)}")
    return {
        name: hashlib.sha256(path.read_bytes()).hexdigest()
        for name, path in distributions.items()
    }


def published_hashes(version: str) -> dict[str, str]:
    url = (
        f"https://pypi.org/pypi/chematic/{version}/json"
        f"?release-verification={time.time_ns()}"
    )
    request = urllib.request.Request(url, headers={"Cache-Control": "no-cache"})
    with urllib.request.urlopen(request, timeout=20) as response:
        payload = json.load(response)
    return {entry["filename"]: entry["digests"]["sha256"] for entry in payload["urls"]}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dist", type=Path, required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--verify-published", action="store_true")
    args = parser.parse_args()
    local = local_hashes(args.dist)
    check_layout(set(local), args.version)
    check_licenses(args.dist, args.version)
    print(f"Complete PyPI distribution matrix: {len(local)} files")
    if not args.verify_published:
        return
    for attempt in range(20):
        try:
            published = published_hashes(args.version)
        except (OSError, ValueError):
            published = {}
        if published == local:
            print(f"PyPI hashes match all {len(local)} built distributions")
            return
        if set(published) == set(local):
            raise SystemExit("PyPI file names match, but one or more SHA-256 hashes differ")
        if attempt < 19:
            time.sleep(15)
    raise SystemExit(f"PyPI file set differs: missing={sorted(set(local) - set(published))} extra={sorted(set(published) - set(local))}")


if __name__ == "__main__":
    main()
