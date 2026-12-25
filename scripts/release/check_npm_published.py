#!/usr/bin/env python3
"""Decide whether the npm publish step can be skipped for this release.

npm versions are immutable, so a re-run of the Release workflow skips a
version that is already there. That is only right when the published package
was built from the commit being released: after a partly failed run and a
moved tag, npm would otherwise keep the old commit while crates.io and PyPI
get the new one (``formal/tla/Release.tla`` shows the trace).

Prints ``already_published=true`` when ``name@version`` exists and its
``gitHead`` is ``--commit``, and ``already_published=false`` when the registry
says the version does not exist. Anything else (another commit, no
``gitHead``, a registry error) fails.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from typing import Callable

SHA = re.compile(r"[0-9a-f]{40}\Z")


class PublishedMismatch(RuntimeError):
    pass


def npm_view(spec: str) -> tuple[int, str]:
    result = subprocess.run(
        ["npm", "view", spec, "version", "gitHead", "--json"],
        text=True,
        stdout=subprocess.PIPE,
        check=False,
    )
    return result.returncode, result.stdout


def already_published(
    name: str, version: str, commit: str, view: Callable[[str], tuple[int, str]] = npm_view
) -> bool:
    spec = f"{name}@{version}"
    code, out = view(spec)
    try:
        data = json.loads(out)
    except ValueError:
        raise PublishedMismatch(f"{spec}: unreadable registry answer (npm exit {code})") from None
    if not isinstance(data, dict):
        raise PublishedMismatch(f"{spec}: unexpected registry answer")
    if code != 0:
        error = data.get("error")
        if isinstance(error, dict) and error.get("code") == "E404":
            return False
        raise PublishedMismatch(f"{spec}: registry lookup failed (npm exit {code})")
    if data.get("version") != version:
        raise PublishedMismatch(f"{spec}: unexpected registry answer")
    head = data.get("gitHead")
    if head != commit:
        raise PublishedMismatch(
            f"{spec} is already published from {head or 'an unrecorded commit'}, "
            f"not from {commit}; release a new version"
        )
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-json", required=True)
    parser.add_argument("--commit", required=True)
    args = parser.parse_args()
    if not SHA.match(args.commit):
        print("::error::--commit must be a full commit SHA", file=sys.stderr)
        return 1
    with open(args.package_json, encoding="utf-8") as handle:
        package = json.load(handle)
    name, version = package["name"], package["version"]
    try:
        published = already_published(name, version, args.commit)
    except PublishedMismatch as error:
        print(f"::error::{error}", file=sys.stderr)
        return 1
    if published:
        print(f"{name}@{version} is already published from this commit; skipping.")
    line = f"already_published={'true' if published else 'false'}\n"
    sys.stdout.write(line)
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as out:
            out.write(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
