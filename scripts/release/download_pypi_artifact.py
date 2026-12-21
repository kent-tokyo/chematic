#!/usr/bin/env python3
"""Download the exact chematic wheel or sdist used by release verification."""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

WAIT_SECONDS = 300
POLL_SECONDS = 15


def missing_distribution(output: str, requirement: str) -> bool:
    # A network or TLS error can also end in pip's "no matching distribution"
    # summary. Preserve that failure instead of treating it as index lag.
    return (
        f"ERROR: No matching distribution found for {requirement}" in output.splitlines()
        and "Could not fetch URL" not in output
        and "Retrying (" not in output
    )


def download(
    version: str,
    kind: str,
    dest: Path,
    *,
    wait_seconds: float = WAIT_SECONDS,
    poll_seconds: float = POLL_SECONDS,
) -> int:
    requirement = f"chematic=={version}"
    binary_policy = "--only-binary=:all:" if kind == "wheel" else "--no-binary=:all:"
    command = [
        sys.executable, "-m", "pip", "download", "--disable-pip-version-check",
        "--no-input", "--no-color", "--no-cache-dir", "--no-deps", binary_policy,
        # Override PIP_RETRIES=0: without a retry, pip can hide DNS failures
        # behind the same "no matching distribution" text as index lag.
        "--retries", "1", "--timeout", "10",
        "--dest", str(dest), requirement,
    ]
    deadline = time.monotonic() + wait_seconds
    attempt = 0
    last_output = ""
    while (remaining := deadline - time.monotonic()) > 0:
        attempt += 1
        try:
            result = subprocess.run(
                command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, errors="replace", timeout=remaining,
            )
        except subprocess.TimeoutExpired as error:
            output = error.stdout
            if isinstance(output, bytes):
                output = output.decode(errors="replace")
            if output:
                print(output, file=sys.stderr, end="")
            break
        if result.returncode == 0:
            print(result.stdout, end="")
            return 0
        last_output = result.stdout
        if not missing_distribution(last_output, requirement):
            print(last_output, file=sys.stderr, end="")
            return result.returncode
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            break
        delay = min(poll_seconds, remaining)
        print(
            f"pip cannot find the {kind} for {requirement} on this runner "
            f"(attempt {attempt}); retrying in {delay:g}s.",
            flush=True,
        )
        time.sleep(delay)
    print(last_output, file=sys.stderr, end="")
    print(f"Could not download the {kind} for {requirement} within {wait_seconds:g}s.", file=sys.stderr)
    return 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("version")
    parser.add_argument("--kind", choices=("wheel", "sdist"), default="wheel")
    parser.add_argument("--dest", type=Path, required=True)
    args = parser.parse_args()
    return download(args.version, args.kind, args.dest)


if __name__ == "__main__":
    raise SystemExit(main())
