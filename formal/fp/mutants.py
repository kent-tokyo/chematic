"""Wrong variants of crates/chematic-fp/src/search.rs for mutate-search.sh.

Each mutant replaces one exact piece of text (which must occur once) and
names the verdict `fp-check search` must report.
"""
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
        # Target the fixed-cutoff loop. The adaptive loop has its own bound.
        "\n                        if lower_bound > max_distance {",
        "\n                        if lower_bound >= max_distance {",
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
        "                .filter(|&i| self.fingerprints[i] == *query_fp)\n",
        "",
        "FALSE_POSITIVE",
    ),
]


def main() -> None:
    cmd = sys.argv[1]
    if cmd == "count":
        print(len(MUTANTS))
        return
    name, old, new, expect = MUTANTS[int(sys.argv[2])]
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
