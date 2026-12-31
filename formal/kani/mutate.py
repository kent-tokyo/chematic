#!/usr/bin/env python3
"""Plant one bug at a time in a copy of bitvec.rs; the named proof must then
fail. The source tree is never edited."""

import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parent.parent
BITVEC = Path("crates/chematic-fp/src/bitvec.rs")
SOURCE = (root / BITVEC).read_text(encoding="utf-8")

# (proof that must fail, bug, type whose impl is changed, old text, new text)
MUTANTS = [
    ("set_changes_only_its_bit", "set writes the neighbouring bit", "BitVec2048", "|= 1u64 << (bit % 64)", "|= 1u64 << ((bit % 64) ^ 1)"),
    ("set_changes_only_its_bit", "set clears the rest of the word", "BitVec2048", "|= 1u64 << (bit % 64)", "= 1u64 << (bit % 64)"),
    ("and_or_are_bitwise", "and computes or", "BitVec2048", "*out = a & b;", "*out = a | b;"),
    ("and_or_are_bitwise", "or computes xor", "BitVec2048", "*out = a | b;", "*out = a ^ b;"),
    ("popcount_adds_every_word_once", "popcount skips the first word", "BitVec2048", "self.words.iter().map", "self.words.iter().skip(1).map"),
    ("intersection_popcount_counts_the_and", "intersection_popcount drops a lane", "BitVec2048", "c0 + c1 + c2 + c3", "c0 + c1 + c2"),
    ("fold_512_is_xor_of_parts", "fold computes or", "BitVec2048", "current.words[i] ^ current", "current.words[i] | current"),
    ("fold_rejects_every_other_width", "fold accepts 128", "BitVec2048", "256 | 512 | 1024),", "128 | 256 | 512 | 1024),"),
    ("parity_fold_128_is_xor_of_parts", "parity fold swaps its halves", "BitVec2048", "folded[1] ^= pair[1]", "folded[1] ^= pair[0]"),
    ("bytes_keep_bit_positions", "bytes are big-endian", "BitVec2048", "word.to_le_bytes()", "word.to_be_bytes()"),
    ("conversions_keep_every_bit", "conversion back shifts a word", "BitVecN", "arr[i] = w;", "arr[i ^ 1] = w;"),
    ("n_set_rejects_every_index_out_of_range", "BitVecN::set accepts index = width", "BitVecN", "bit < self.bits,", "bit <= self.bits,"),
    ("n_width_65", "BitVecN::to_le_bytes drops a partial byte", "BitVecN", "bytes.truncate(self.bits.div_ceil(8))", "bytes.truncate(self.bits / 8)"),
]


def plant(kind: str, old: str, new: str) -> str:
    start = SOURCE.index(f"impl {kind} {{")
    end = SOURCE.index("\n}\n", start)
    body = SOURCE[start:end]
    if old not in body:
        sys.exit(f"mutant text not found in impl {kind}: {old}")
    return SOURCE[:start] + body.replace(old, new, 1) + SOURCE[end:]


def survives(mutant) -> bool:
    proof, name, kind, old, new = mutant
    with tempfile.TemporaryDirectory() as temp:
        tree = Path(temp)
        shutil.copytree(here, tree / "formal/kani", ignore=shutil.ignore_patterns("target"))
        (tree / BITVEC).parent.mkdir(parents=True)
        (tree / BITVEC).write_text(plant(kind, old, new), encoding="utf-8")
        # A counterexample is quick to find, and always with the bundled solver.
        result = subprocess.run(
            ["cargo", "kani", "--exact", "--harness", f"proofs::{proof}", "--solver", "cadical"],
            cwd=tree / "formal/kani", capture_output=True, text=True,
            env={k: v for k, v in os.environ.items() if k != "CARGO_TARGET_DIR"},
        )
    # Only a refuted property counts, not a compile error or a crash.
    killed = result.returncode != 0 and re.search(r"^ \*\* [1-9]\d* of \d+ failed", result.stdout, re.M)
    print(f"mutant {'killed' if killed else 'SURVIVED'}: {name} ({proof})", flush=True)
    if not killed:
        print((result.stdout + result.stderr)[-2000:], file=sys.stderr)
    return not killed


with ThreadPoolExecutor(int(os.environ.get("KANI_JOBS", "3"))) as pool:
    sys.exit(any(list(pool.map(survives, MUTANTS))))
