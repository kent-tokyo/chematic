#!/usr/bin/env python3
"""Publish the checked-out release, reconciling uncertain registry responses.

A pre-existing or ambiguously accepted version is accepted only when the
registry checksum matches the locally packaged crate. A missing or unavailable
registry observation is never treated as successful publication.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
import tarfile
import time
import tomllib
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NAME = re.compile(r"[a-zA-Z0-9_-]+\Z")
VERSION = re.compile(r"[0-9]+\.[0-9]+\.[0-9]+\Z")
DIGEST = re.compile(r"[0-9a-f]{64}\Z")
SHA = re.compile(r"[0-9a-f]{40}\Z")
TRANSIENT = re.compile(
    r"(?:(?:http(?:/\d(?:\.\d)?)?(?:\s+status)?|status(?:\s+code)?|response|got|returned|error)\s*[:=]?\s*(?:5\d\d|429)\b|\b(?:5\d\d\s+(?:internal server error|bad gateway|service unavailable|gateway timeout)|429\s+too many requests)\b|timed?\s*out|connection (?:reset|closed)|"
    r"could not resolve host|failed to select a version for the requirement)", re.I
)
EXISTS = re.compile(r"already (?:uploaded|exists)", re.I)


class PublicationError(RuntimeError):
    pass


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_archive(path: Path, name: str, version: str, expected_commit: str) -> str:
    """Check the package's recorded source and return its exact SHA-256."""
    with tarfile.open(path, "r:gz") as archive:
        try:
            member = archive.extractfile(f"{name}-{version}/.cargo_vcs_info.json")
        except KeyError as exc:
            raise PublicationError(f"{name}: package lacks .cargo_vcs_info.json") from exc
        if member is None:
            raise PublicationError(f"{name}: package lacks .cargo_vcs_info.json")
        vcs = json.load(member)
    if vcs.get("git", {}).get("sha1") != expected_commit:
        raise PublicationError(f"{name}: packaged commit differs from release checkout")
    return sha256_file(path)


def registry_observation(name: str, version: str) -> tuple[str, str | None]:
    """Return present/missing/unknown and a checksum for a present version."""
    url = f"https://crates.io/api/v1/crates/{name}/{version}"
    req = urllib.request.Request(url, headers={"User-Agent": "chematic-release-check (https://github.com/kent-tokyo/chematic)"})
    try:
        with urllib.request.urlopen(req, timeout=20) as response:
            payload = json.load(response)
    except urllib.error.HTTPError as exc:
        return ("missing", None) if exc.code == 404 else ("unknown", None)
    except (OSError, ValueError):
        return "unknown", None
    item = payload.get("version", {}) if isinstance(payload, dict) else {}
    if not isinstance(item, dict):
        return "unknown", None
    checksum = item.get("checksum")
    if (item.get("num") != version or item.get("crate") != name or item.get("yanked") is not False
            or not isinstance(checksum, str) or not DIGEST.fullmatch(checksum)):
        return "unknown", None
    return "present", checksum


def reconcile(name: str, version: str, expected: str, *, observe=registry_observation,
              sleep=time.sleep, attempts: int = 8, delay: float = 5) -> str:
    """Wait for a conclusive matching observation; mismatch fails closed."""
    saw_unknown = False
    for number in range(attempts):
        state, digest = observe(name, version)
        if state == "present":
            if digest != expected:
                raise PublicationError(f"{name} {version}: registry checksum differs from local package")
            return "matched"
        if state not in ("missing", "unknown"):
            raise PublicationError("invalid registry observation")
        saw_unknown |= state == "unknown"
        if number + 1 < attempts:
            sleep(delay)
    # A final 404 does not erase earlier unavailable observations. In
    # particular, after an ambiguous upload failure the version may have
    # appeared and disappeared behind inconsistent registry responses. Only
    # a complete window of missing responses permits another publish attempt.
    return "unknown" if saw_unknown or attempts == 0 else "missing"


def publish_one(name: str, version: str, expected: str, *, run, observe=registry_observation,
                sleep=time.sleep, max_attempts: int = 3) -> None:
    """Reconcile first and after errors; retry only known transient failures."""
    state, found = observe(name, version)
    if state == "present":
        if found != expected:
            raise PublicationError(f"{name} {version}: registry checksum differs from local package")
        state = "matched"
    elif state == "unknown":
        state = reconcile(name, version, expected, observe=observe, sleep=sleep)
    elif state != "missing":
        raise PublicationError("invalid registry observation")
    if state == "matched":
        print(f"{name} {version}: already published with matching checksum", flush=True)
        return
    if state != "missing":
        raise PublicationError(f"{name} {version}: registry status unavailable")
    for attempt in range(max_attempts):
        result = run(name)
        if result.returncode == 0:
            # Cargo's success is not a substitute for the registry observation.
            if reconcile(name, version, expected, observe=observe, sleep=sleep) != "matched":
                raise PublicationError(f"{name} {version}: publication not confirmed by registry")
            print(f"{name} {version}: published and checksum verified", flush=True)
            return
        output = result.stdout or ""
        state = reconcile(name, version, expected, observe=observe, sleep=sleep)
        if state == "matched":
            print(f"{name} {version}: registry confirmed after cargo error", flush=True)
            return
        if state != "missing":
            raise PublicationError(f"{name} {version}: registry status unavailable after cargo error")
        if EXISTS.search(output) or not TRANSIENT.search(output) or attempt + 1 == max_attempts:
            print(output[-2000:], file=sys.stderr, flush=True)
            raise PublicationError(f"{name} {version}: cargo publish failed; registry has no confirmed matching version")
        print(f"{name}: transient publication failure; retrying after reconciliation", file=sys.stderr, flush=True)
        sleep(min(30 * (2 ** attempt), 120))
    raise PublicationError(f"{name} {version}: retry limit reached")


def run_command(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(args, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)


def package_with_retry(name: str, target: str, *, run=run_command, sleep=time.sleep, max_attempts=6) -> None:
    """Handle index propagation and transient errors before publication starts."""
    for attempt in range(max_attempts):
        package = run(["cargo", "package", "--locked", "--no-verify", "--target-dir", target, "-p", name])
        if package.returncode == 0:
            return
        output = package.stdout or ""
        if not TRANSIENT.search(output) or attempt + 1 == max_attempts:
            raise PublicationError(f"{name}: cargo package failed: {output[-2000:]}")
        print(f"{name}: transient packaging failure; retrying", file=sys.stderr, flush=True)
        sleep(min(30 * (2 ** attempt), 120))


def required_chemilva(crates: list[str], root: Path = ROOT) -> dict[str, str]:
    """{chemilva crate: version} that the listed chematic crates depend on."""
    needed = {}
    for name in crates:
        manifest = tomllib.loads((root / "crates" / name / "Cargo.toml").read_text())
        for dep, spec in manifest.get("dependencies", {}).items():
            if dep.startswith("chemilva"):
                needed[dep] = spec if isinstance(spec, str) else spec["version"]
    return needed


def require_chemilva_published(crates: list[str], *, observe=registry_observation) -> None:
    for name, version in sorted(required_chemilva(crates).items()):
        if observe(name, version)[0] != "present":
            raise PublicationError(
                f"{name} {version} is not on crates.io; publish it from kent-tokyo/chemilva first"
            )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--tag", required=True)
    args = parser.parse_args()
    version = tomllib.loads((ROOT / "Cargo.toml").read_text())["workspace"]["package"]["version"]
    if not VERSION.fullmatch(version) or args.tag != f"v{version}" or not SHA.fullmatch(args.commit):
        raise PublicationError("invalid release version, tag or commit")
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    tag = subprocess.check_output(["git", "rev-parse", f"refs/tags/{args.tag}^{{commit}}"], cwd=ROOT, text=True).strip()
    dirty = subprocess.check_output(["git", "status", "--porcelain", "--untracked-files=normal"], cwd=ROOT, text=True)
    if head != args.commit or tag != args.commit or dirty:
        raise PublicationError("checkout, tag and release commit must match and worktree must be clean")
    graph = subprocess.check_output([sys.executable, "scripts/checks/check_publish_graph.py"], cwd=ROOT, text=True)
    _, separator, tail = graph.partition("Safe publish order:\n")
    crates = tail.split()
    if not separator or not crates or len(set(crates)) != len(crates) or any(not NAME.fullmatch(n) for n in crates):
        raise PublicationError("invalid publish order")
    # Fail before publishing anything if a hand-published dependency is absent.
    require_chemilva_published(crates)
    # Fix the output directory even when the runner inherits CARGO_TARGET_DIR.
    target = str(ROOT / "target")
    for name in crates:
        package_with_retry(name, target)
        archive = ROOT / "target" / "package" / f"{name}-{version}.crate"
        expected = verify_archive(archive, name, version, args.commit)
        publish_one(name, version, expected, run=lambda crate: run_command(
            ["cargo", "publish", "--locked", "--target-dir", target, "-p", crate]))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (PublicationError, OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f"::error::{exc}", file=sys.stderr)
        raise SystemExit(1) from exc
