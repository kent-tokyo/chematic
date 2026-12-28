#!/usr/bin/env python3
"""Each mutant puts one wrong step into crates/chematic-fp/src/bitvec.rs
(restored afterwards) and judge.sh must then fail. Refuses to run if the file
has local edits."""

import os
import subprocess
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parent.parent
source = root / "crates/chematic-fp/src/bitvec.rs"

MUTANTS = [
    ("set writes the neighbouring bit", "self.words[bit / 64] |= 1u64 << (bit % 64);\n    }\n\n    /// Return the value of bit `bit`.\n    ///\n    /// # Panics\n    /// Panics if `bit >= 2048`.",
     "self.words[bit / 64] |= 1u64 << ((bit % 64) ^ 1);\n    }\n\n    /// Return the value of bit `bit`.\n    ///\n    /// # Panics\n    /// Panics if `bit >= 2048`."),
    ("intersection_popcount drops a lane", "c0 + c1 + c2 + c3", "c0 + c1 + c2"),
    ("and computes or", "*out = a & b;", "*out = a | b;"),
    ("or computes xor", "*out = a | b;", "*out = a ^ b;"),
    ("two empty vectors have similarity 0", "let union = a + b - intersection;\n        if union == 0.0 {\n            1.0\n        } else {\n            intersection / union\n        }\n    }\n\n    /// Dice",
     "let union = a + b - intersection;\n        if union == 0.0 {\n            0.0\n        } else {\n            intersection / union\n        }\n    }\n\n    /// Dice"),
    ("Dice forgets the factor 2", "2.0 * intersection / denom", "intersection / denom"),
    ("BitVecN tanimoto skips a word", "for (a, b) in self.words.iter().zip(other.words.iter()) {\n            intersection", "for (a, b) in self.words.iter().zip(other.words.iter()).skip(1) {\n            intersection"),
]


def run(*args, **kwargs):
    return subprocess.run(args, capture_output=True, text=True, **kwargs)


def build():
    result = run("cargo", "build", "--release", "--quiet", cwd=here / "harness")
    if result.returncode:
        sys.exit(result.stderr)


def main() -> int:
    if run("git", "-C", str(root), "diff", "--quiet", "--", str(source)).returncode:
        sys.exit(f"refusing: {source} has local edits")
    original = source.read_text(encoding="utf-8")
    status = 0
    try:
        for name, old, new in MUTANTS:
            if original.count(old) != 1:
                sys.exit(f"mutant '{name}': text found {original.count(old)} times, expected once")
            source.write_text(original.replace(old, new), encoding="utf-8")
            build()
            if run(str(here / "judge.sh"), "1", "200").returncode == 1:
                print(f"mutant killed: {name}")
            else:
                print(f"mutant survived: {name}", file=sys.stderr)
                status = 1
            source.write_text(original, encoding="utf-8")
    finally:
        source.write_text(original, encoding="utf-8")
        build()
    return status


if __name__ == "__main__":
    os.environ.setdefault("CARGO_TARGET_DIR", str(root / "target"))
    sys.exit(main())
