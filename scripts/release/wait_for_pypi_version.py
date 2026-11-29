#!/usr/bin/env python3
"""Wait until pip's PyPI index, as seen from this runner, lists a version.

Right after an upload the PyPI JSON API can show the files while the simple
index served to a given runner region is still stale, so ``pip install
chematic==X`` fails with "No matching distribution". That failure needed a
manual re-run of the published-wheel jobs on v1.2.3, v1.2.4, v1.2.6 and
v1.2.7. Polling the same simple index pip reads, from the same runner, before
installing removes the race.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request

INDEX = "https://pypi.org/simple/{project}/"


def listed(page: dict, version: str, kind: str) -> bool:
    prefix = f"chematic-{version}"
    for entry in page.get("files", []):
        name = entry.get("filename", "")
        if kind == "sdist" and name == f"{prefix}.tar.gz":
            return True
        if kind == "wheel" and name.startswith(f"{prefix}-") and name.endswith(".whl"):
            return True
    return False


def fetch(project: str) -> dict:
    request = urllib.request.Request(
        INDEX.format(project=project),
        headers={
            "Accept": "application/vnd.pypi.simple.v1+json",
            "Cache-Control": "no-cache",
        },
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        return json.load(response)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("version")
    parser.add_argument("--project", default="chematic")
    parser.add_argument("--kind", choices=("wheel", "sdist"), default="wheel")
    parser.add_argument("--minutes", type=float, default=20)
    parser.add_argument("--poll-seconds", type=float, default=20)
    args = parser.parse_args()
    deadline = time.monotonic() + args.minutes * 60
    attempt = 0
    while True:
        attempt += 1
        try:
            if listed(fetch(args.project), args.version, args.kind):
                print(f"{args.project} {args.version} {args.kind} is on the index (attempt {attempt})")
                return 0
            print(f"{args.project} {args.version} {args.kind} not on the index yet (attempt {attempt})")
        except Exception as error:  # transient network errors are retried
            print(f"index lookup failed (attempt {attempt}): {error}")
        if time.monotonic() >= deadline:
            print(f"gave up after {args.minutes} minutes", file=sys.stderr)
            return 1
        time.sleep(args.poll_seconds)


if __name__ == "__main__":
    raise SystemExit(main())
