"""JSON Lines readers used by validation and report scripts."""

import json
from pathlib import Path


def read_jsonl_default(path):
    """Read nonblank lines using the platform default text encoding."""
    with open(path) as stream:
        return [json.loads(line.strip()) for line in stream if line.strip()]


def read_jsonl_default_lines(path):
    """Read nonblank default-encoded lines without stripping parser input."""
    with open(path) as stream:
        return [json.loads(line) for line in stream if line.strip()]


def read_jsonl_utf8_lines(path: Path):
    """Read nonblank UTF-8 lines using text-file newline semantics."""
    with path.open(encoding="utf-8") as stream:
        return [json.loads(line) for line in stream if line.strip()]


def read_jsonl_utf8_text(path: Path):
    """Read nonblank lines using UTF-8 and str.splitlines semantics."""
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
