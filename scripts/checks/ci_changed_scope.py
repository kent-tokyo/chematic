#!/usr/bin/env python3
"""Classify a change set so CI can skip lanes the change cannot affect.

Reads changed paths (one per line) from stdin and writes GitHub Actions
outputs (``key=value`` lines) to ``$GITHUB_OUTPUT`` or stdout:

* ``code``     -- ``false`` only when every path is documentation, Lean
  proofs, Markdown, or a workflow other than the CI/Security ones.
  Benchmark JSON and fixtures are code: crate tests read them.
  The heavy Rust/Python/WASM test lanes skip when it is ``false``.
* ``deps``     -- ``true`` when a Cargo manifest, lockfile or deny policy
  changed (cargo audit / cargo deny inputs).
* ``crates``   -- ``true`` when anything under ``crates/`` changed (parser
  security corpus input).
* ``codeql``   -- JSON list of CodeQL languages whose sources changed; the
  small ``actions`` analysis when there are none, so that every commit has a
  CodeQL result (OpenSSF Scorecard SAST).

``--all`` (or an empty or truncated listing) marks everything as changed, so
an unknown change set never skips a lane.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Iterable

ALL_CODEQL = ["actions", "c-cpp", "javascript-typescript", "python", "rust"]

# Workflows whose edits can change what the skippable lanes do.
CI_WORKFLOWS = {
    ".github/workflows/ci.yml",
    ".github/workflows/security.yml",
}

NON_CODE_PREFIXES = ("docs/", "formal/")

# Documentation that a skippable test lane reads.
CODE_EXCEPTIONS = {
    "docs/reference/standardization-parents.md",  # chematic-py test_parent_api_docs
}


def is_non_code(path: str) -> bool:
    if path in CI_WORKFLOWS or path in CODE_EXCEPTIONS:
        return False
    if path.startswith(".github/workflows/"):
        return True
    if path.startswith(NON_CODE_PREFIXES):
        return True
    return path.endswith(".md")


def is_deps(path: str) -> bool:
    name = path.rsplit("/", 1)[-1]
    return name in {"Cargo.toml", "Cargo.lock", "deny.toml"} or path.startswith(
        ".cargo/"
    )


def codeql_languages(paths: Iterable[str]) -> list[str]:
    langs: set[str] = set()
    for path in paths:
        name = path.rsplit("/", 1)[-1]
        ext = name.rsplit(".", 1)[-1].lower() if "." in name else ""
        if path.startswith(".github/"):
            langs.add("actions")
        if ext == "rs" or name in {"Cargo.toml", "Cargo.lock", "build.rs"}:
            langs.add("rust")
        if ext in {"c", "h", "cc", "cpp", "hpp", "cxx"}:
            langs.add("c-cpp")
        if ext in {"py", "pyi"}:
            langs.add("python")
        if ext in {"js", "mjs", "cjs", "ts", "tsx", "jsx"}:
            langs.add("javascript-typescript")
    return [lang for lang in ALL_CODEQL if lang in langs] or ["actions"]


def classify(paths: list[str], everything: bool) -> dict[str, str]:
    if everything or not paths:
        return {
            "code": "true",
            "deps": "true",
            "crates": "true",
            "codeql": json.dumps(ALL_CODEQL),
        }
    return {
        "code": "false" if all(is_non_code(p) for p in paths) else "true",
        "deps": "true" if any(is_deps(p) for p in paths) else "false",
        "crates": "true" if any(p.startswith("crates/") for p in paths) else "false",
        "codeql": json.dumps(codeql_languages(paths)),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="treat everything as changed")
    parser.add_argument(
        "--expected-count",
        type=int,
        default=None,
        help="number of files the API reported; a shorter listing means truncation",
    )
    args = parser.parse_args(argv)
    paths = [line.strip() for line in sys.stdin if line.strip()]
    everything = args.all or (
        args.expected_count is not None and len(paths) < args.expected_count
    )
    result = classify(paths, everything)
    lines = "".join(f"{k}={v}\n" for k, v in result.items())
    out = os.environ.get("GITHUB_OUTPUT")
    if out:
        with open(out, "a", encoding="utf-8") as handle:
            handle.write(lines)
    sys.stdout.write(lines)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
