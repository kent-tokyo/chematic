#!/usr/bin/env python3
"""Decide whether a stuck release may be finished from ``main``.

A tag's Release run cannot finish when GitHub never gives one of its macOS
wheel jobs a runner. The recovery (``recover_tag`` and ``recover_run_id``
inputs of the Release workflow) builds only the macOS wheels that run lacks,
from the tag, on an Intel runner, and reuses every other file of the original
run. This check allows it only when

* the tag is on ``main`` and its workspace version matches,
* the given run is that tag's Release run, is finished and did not succeed,
* everything in that run except a macOS wheel job and the MCP Bundle, which
  is built again, passed, and
* the version is on no registry and has no GitHub Release.

Any other answer, including a registry that does not respond, is an error.
Prints ``version``, ``commit`` and the ``targets`` to rebuild (a JSON list),
also to ``GITHUB_OUTPUT``.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tomllib
import urllib.error
import urllib.request
from pathlib import Path
from typing import Callable
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = ".github/workflows/publish-pypi.yml"
TAG = re.compile(r"v[0-9]+\.[0-9]+\.[0-9]+\Z")
PYTHONS = ("3.9", "3.10", "3.11", "3.12", "3.13", "3.14", "3.15")
# The jobs a recovery may rebuild, by wheel target. It rebuilds a whole target.
MACOS_JOBS = {
    target: tuple(f"macos ({target}, part {part})" for part in (1, 2)) for target in ("x86_64", "aarch64")
}
# The recovery builds the whole MCP Bundle again, so none of its jobs need to
# have passed.
REBUILT_PREFIX = "MCPB / "
REQUIRED = {
    "Verify release tag",
    "Release source qualified",
    "sdist",
    "Build Linux riscv64 wheels",
    "Build chematic-names-cjk",
    *(f"Test Linux riscv64 wheel (QEMU, {v})" for v in ("3.12", "3.13", "3.14", "3.15")),
    *(f"linux (ubuntu-24.04, x86_64, {v})" for v in PYTHONS),
    *(f"linux (ubuntu-24.04-arm, aarch64, {v})" for v in PYTHONS),
    *(f"windows ({v})" for v in PYTHONS),
}


class RecoveryRefused(RuntimeError):
    pass


def check_run(run: dict, jobs: list[dict], tag: str, commit: str) -> list[str]:
    """Require the tag's own finished Release run, lacking only macOS wheels.

    Returns the targets to rebuild.
    """
    expected = {"head_sha": commit, "head_branch": tag, "event": "push", "path": WORKFLOW}
    for key, value in expected.items():
        if run.get(key) != value:
            raise RecoveryRefused(f"run {key} is {run.get(key)!r}, expected {value!r}")
    if run.get("status") != "completed":
        raise RecoveryRefused(f"the Release run is still {run.get('status')}; wait for it or cancel it first")
    if run.get("conclusion") == "success":
        raise RecoveryRefused("the Release run succeeded; there is nothing to recover")
    results = {job["name"]: job.get("conclusion") for job in jobs}
    missing = sorted(name for name in REQUIRED if results.get(name) != "success")
    if missing:
        raise RecoveryRefused(f"jobs without a success: {', '.join(missing)}")
    targets = [
        target for target, names in MACOS_JOBS.items() if any(results.get(name) != "success" for name in names)
    ]
    if not targets:
        raise RecoveryRefused("all macOS wheel jobs passed; re-run the failed jobs of the Release run instead")
    allowed = REQUIRED.union(*MACOS_JOBS.values())
    other = sorted(
        name
        for name, result in results.items()
        if name not in allowed and not name.startswith(REBUILT_PREFIX) and result not in ("success", "skipped")
    )
    if other:
        raise RecoveryRefused(f"other jobs did not pass: {', '.join(other)}")
    return targets


def http_status(url: str) -> int:
    headers = {"User-Agent": "chematic-release-check (https://github.com/kent-tokyo/chematic)"}
    if url.startswith("https://api.github.com/"):
        headers["Authorization"] = f"Bearer {os.environ['GH_TOKEN']}"
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=30) as response:
            return response.status
    except urllib.error.HTTPError as error:
        return error.code


def publication_urls(version: str, crates: list[str], repo: str) -> list[str]:
    return [
        *(f"https://crates.io/api/v1/crates/{name}/{version}" for name in crates),
        *(f"https://pypi.org/pypi/{name}/{version}/json" for name in ("chematic", "chematic-names-cjk")),
        *(
            f"https://registry.npmjs.org/{quote(name, safe='@')}/{version}"
            for name in ("@kent-tokyo/chematic", "@kent-tokyo/chematic-lite")
        ),
        f"https://api.github.com/repos/{repo}/releases/tags/v{version}",
    ]


def check_unpublished(urls: list[str], status: Callable[[str], int] = http_status) -> None:
    """Require a definite "not found" for every place the version could be."""
    for url in urls:
        code = status(url)
        if code == 200:
            raise RecoveryRefused(f"already published: {url}")
        if code != 404:
            raise RecoveryRefused(f"no definite answer (HTTP {code}): {url}")


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True, text=True).stdout


def publishable_crates(commit: str) -> list[str]:
    names = []
    for path in git("ls-tree", "-r", "--name-only", commit, "crates").split():
        if re.fullmatch(r"crates/[^/]+/Cargo\.toml", path):
            package = tomllib.loads(git("show", f"{commit}:{path}"))["package"]
            if package.get("publish", True) is not False:
                names.append(package["name"])
    if not names:
        raise RecoveryRefused("no publishable crate at the tag")
    return names


def gh_api(path: str) -> dict:
    return json.loads(subprocess.run(["gh", "api", path], check=True, capture_output=True, text=True).stdout)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--repo", required=True)
    args = parser.parse_args()
    if not TAG.match(args.tag) or not re.fullmatch(r"[0-9]+", args.run_id):
        raise RecoveryRefused("--tag must be vX.Y.Z and --run-id a number")
    version = args.tag[1:]
    commit = git("rev-parse", f"refs/tags/{args.tag}^{{commit}}").strip()
    if subprocess.run(["git", "merge-base", "--is-ancestor", commit, "origin/main"], cwd=ROOT).returncode:
        raise RecoveryRefused(f"{args.tag} is not on main")
    workspace = tomllib.loads(git("show", f"{commit}:Cargo.toml"))["workspace"]["package"]["version"]
    if workspace != version:
        raise RecoveryRefused(f"{args.tag} has workspace version {workspace}")
    run_path = f"repos/{args.repo}/actions/runs/{args.run_id}"
    listing = gh_api(f"{run_path}/jobs?filter=latest&per_page=100")
    if listing["total_count"] != len(listing["jobs"]):
        raise RecoveryRefused("the job list of the Release run is incomplete")
    targets = check_run(gh_api(run_path), listing["jobs"], args.tag, commit)
    check_unpublished(publication_urls(version, publishable_crates(commit), args.repo))
    lines = f"version={version}\ncommit={commit}\ntargets={json.dumps(targets)}\n"
    sys.stdout.write(lines)
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as out:
            out.write(lines)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RecoveryRefused, OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        print(f"::error::{error}", file=sys.stderr)
        raise SystemExit(1) from error
