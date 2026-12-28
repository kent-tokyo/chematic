#!/usr/bin/env python3
"""Each mutant puts one wrong step into one of the checked Rust files (restored
afterwards) and judge.sh must then fail. Refuses to run if a file has local
edits."""

import os
import subprocess
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parent.parent
BITVEC = root / "crates/chematic-fp/src/bitvec.rs"
RINGS = root / "crates/chematic-smiles/src/parser/open_rings.rs"
BUILDER = root / "crates/chematic-core/src/molecule/builder.rs"
ADJACENCY = root / "crates/chematic-core/src/molecule/adjacency.rs"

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

RING_MUTANTS = [
    ("reopening a label counts it twice", "self.direct_len += usize::from(slot.is_none());", "self.direct_len += 1;"),
    ("closing a label keeps the count", "self.direct_len -= usize::from(value.is_some());", ""),
    ("len ignores labels of 100 and up", "self.direct_len + self.large.len()", "self.direct_len"),
    ("min_label takes the highest small label", ".position(Option::is_some)", ".rposition(Option::is_some)"),
    ("min_label takes the highest large label", "self.large.keys().min().copied()", "self.large.keys().max().copied()"),
]

BUILDER_MUTANTS = [
    ("add_bond forgets the second row", "self.adjacency[b.0 as usize].push((a, bidx));", ""),
    ("add_bond accepts a duplicate", "if nb == b {", "if nb == b && nb != b {"),
    ("add_bond accepts a self bond", "if a == b {", "if a != a {"),
    ("add_bond checks the second index off by one", "if b.0 >= n {", "if b.0 > n {"),
    ("add_bond stores the endpoints reversed", "atom1: a,\n            atom2: b,", "atom1: b,\n            atom2: a,"),
]

ADJACENCY_MUTANTS = [
    ("a fifth neighbour drops the first", "values.extend_from_slice(entries);", "values.extend_from_slice(&entries[1..]);"),
]


def run(*args, **kwargs):
    return subprocess.run(args, capture_output=True, text=True, **kwargs)


def build():
    result = run("cargo", "build", "--release", "--quiet", cwd=here / "harness")
    if result.returncode:
        sys.exit(result.stderr)


def main() -> int:
    groups = [(BITVEC, MUTANTS), (RINGS, RING_MUTANTS), (BUILDER, BUILDER_MUTANTS), (ADJACENCY, ADJACENCY_MUTANTS)]
    mutants = [(path, *m) for path, group in groups for m in group]
    originals = {}
    for path, _ in groups:
        if run("git", "-C", str(root), "diff", "--quiet", "--", str(path)).returncode:
            sys.exit(f"refusing: {path} has local edits")
        originals[path] = path.read_text(encoding="utf-8")
    status = 0
    try:
        for path, name, old, new in mutants:
            original = originals[path]
            if original.count(old) != 1:
                sys.exit(f"mutant '{name}': text found {original.count(old)} times, expected once")
            path.write_text(original.replace(old, new), encoding="utf-8")
            build()
            if run(str(here / "judge.sh"), "1", "200").returncode == 1:
                print(f"mutant killed: {name}")
            else:
                print(f"mutant survived: {name}", file=sys.stderr)
                status = 1
            path.write_text(original, encoding="utf-8")
    finally:
        for path, original in originals.items():
            path.write_text(original, encoding="utf-8")
        build()
    return status


if __name__ == "__main__":
    os.environ.setdefault("CARGO_TARGET_DIR", str(root / "target"))
    sys.exit(main())
