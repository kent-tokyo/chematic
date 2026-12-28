#!/usr/bin/env python3
"""The license files shipped in the Python distributions match their originals.

maturin only packages license files below pyproject.toml, so crates/chematic-py
holds copies.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
COPIES = {
    "LICENSE-MIT": "LICENSE-MIT",
    "LICENSE-APACHE": "LICENSE-APACHE",
    "NOTICE": "NOTICE",
    "THIRD_PARTY_NOTICES.md": "THIRD_PARTY_NOTICES.md",
    "OPSIN-LICENSE": "crates/chematic-iupac/OPSIN-LICENSE",
    "SCIKIT-IMAGE-LICENSE": "crates/chematic-surface/SCIKIT-IMAGE-LICENSE",
    "INCHI-LICENSE": "crates/chematic-inchi/vendor/inchi-src/LICENSE",
    "COORDGEN-NOTICES.md": "crates/chematic-depict/THIRD_PARTY_NOTICES.md",
}


def main() -> int:
    target = ROOT / "crates/chematic-py/licenses"
    problems = [
        f"{name} differs from {source}"
        for name, source in COPIES.items()
        if not (target / name).is_file() or (target / name).read_bytes() != (ROOT / source).read_bytes()
    ]
    problems += [f"unlisted file {p.name}" for p in target.iterdir() if p.name not in COPIES]
    for problem in problems:
        print(problem, file=sys.stderr)
    return int(bool(problems))


if __name__ == "__main__":
    raise SystemExit(main())
