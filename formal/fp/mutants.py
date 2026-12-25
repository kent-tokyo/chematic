"""Wrong variants of crates/chematic-fp/src/search.rs (mutate-search.sh) and,
with MUTANT_SET=delta, of search/dynamic_delta.rs (mutate-delta.sh).

Each mutant replaces one exact piece of text (which must occur once) and
names the verdict `fp-check search` must report.
"""
import os
import sys

MUTANTS = [
    (
        "population lower bound excludes its boundary",
        # Leading newline + 12 spaces: population_bounds, not the indented copy.
        "\n            while lo < query_count && f64::from(lo) / f64::from(query_count) < threshold {",
        "\n            while lo < query_count && f64::from(lo) / f64::from(query_count) <= threshold {",
        "FALSE_NEGATIVE",
    ),
    (
        "parity fold screen also drops the boundary distance",
        # Both cutoff paths share this parity-distance comparison.
        "(qa ^ ca).count_ones() + (qb ^ cb).count_ones() > max_distance",
        "(qa ^ ca).count_ones() + (qb ^ cb).count_ones() >= max_distance",
        "FALSE_NEGATIVE",
    ),
    (
        "binary search treats a passing midpoint as failing",
        "if popcount_tanimoto(mid, query_count, population) < threshold {",
        "if popcount_tanimoto(mid, query_count, population) <= threshold {",
        "FALSE_NEGATIVE",
    ),
    (
        "ties ranked by descending index",
        ".then_with(|| a.0.cmp(&b.0))",
        ".then_with(|| b.0.cmp(&a.0))",
        "MISMATCH",
    ),
    (
        "threshold 1.0 path trusts an equal parity fold without comparing bits",
        "            .filter(|&i| self.fingerprints[i] == *query_fp)\n",
        "",
        "FALSE_POSITIVE",
    ),
]

DELTA_MUTANTS = [
    (
        "write_delta lets a deleted slot come back",
        "                    || (!self.live[i] && target.live[j])\n",
        "",
        "DIFF_RUST_ACCEPTED",
    ),
    (
        "apply_delta deletes an already deleted ID",
        "if last.is_some_and(|prev| id <= prev) || !self.live[pos] {",
        "if last.is_some_and(|prev| id <= prev) {",
        "APPLY_RUST_ACCEPTED",
    ),
    (
        "apply_delta prunes a live slot",
        "|| (self.live[pos] && removed.binary_search(&pos).is_err())",
        "",
        "APPLY_RUST_ACCEPTED",
    ),
    (
        "apply_delta appends an old ID",
        "if id < self.next_id || id >= next ||",
        "if id >= next ||",
        "APPLY_RUST_ACCEPTED",
    ),
    (
        "pruning forgets the live flags",
        "            retain_except(&mut self.live, &prune_positions);\n",
        "            self.live.truncate(self.live.len() - prune_positions.len());\n",
        "APPLY_MISMATCH",
    ),
    (
        "the new next ID is not stored",
        "        self.next_id = next;\n        Ok(())",
        "        let _ = next;\n        Ok(())",
        "APPLY_MISMATCH",
    ),
]


def main() -> None:
    mutants = DELTA_MUTANTS if os.environ.get("MUTANT_SET") == "delta" else MUTANTS
    cmd = sys.argv[1]
    if cmd == "count":
        print(len(mutants))
        return
    name, old, new, expect = mutants[int(sys.argv[2])]
    if cmd == "expect":
        print(expect)
    elif cmd == "apply":
        path = sys.argv[3]
        text = open(path, encoding="utf-8").read()
        if text.count(old) != 1:
            sys.exit(f"mutant '{name}': text found {text.count(old)} times, expected once")
        open(path, "w", encoding="utf-8").write(text.replace(old, new))
        print(name)


if __name__ == "__main__":
    main()
