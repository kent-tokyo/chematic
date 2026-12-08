# Connected bond-first MCS: oxidane McSplit preflight

This is an exploratory comparison, not an adoption benchmark. It compares
chematic source `e98b6f1e` and oxidane source
[`331159e3`](https://github.com/um-univie/oxidane/tree/331159e3d6e0679b28c8a545b0769c85a844e82d)
(version 0.5.2) on an Apple M4, macOS 27.0.1 arm64 and Rust 1.100.0 on
2026-12-09 JST. Both were compiled into the same optimized executable using
the checked-in standalone `Cargo.lock` (SHA-256
`143635691ce337d5ef6d295c57531ed71ab098b6762b453bc6d3af4ffa69c41a`).

## Scope and method

Both engines were asked for a **connected** common substructure, maximizing
bond count and then atom count, matching elements and exact bond orders while
ignoring charge, isotope and stereo. Ring-only and complete-ring constraints
were disabled. The search timeout was 500 ms; chematic's search-node limit was
disabled. Oxidane's connected `find_common_core` uses its line-graph McSplit
search and additional pruning. Parsing was outside the timer; each search's
own graph preparation was inside it. This does not compare chematic's default
atom-first objective or all MCS options.

The fixed 10,000-line corpus has SHA-256
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
Using zero-based nonempty rows, the adjacent set consists of `(241i, 241i+1)`
for `i=0..39`; the cross set consists of `(311i, 311i+157)` for `i=0..29`.
RDKit 2025.09.3 parsed and canonicalized each input first, with stereo retained
in the text. Selection and normalization are reproducible using
`select_inputs.py`. No data are claimed to be independent holdout or a
representative hard-case corpus.

Each normalized pair ran three times, alternating order. Timings exclude
SMARTS generation; each engine's generated query was subsequently parsed and
matched against *both* input molecules by RDKit. A query had to match both and
have the reported atom/bond counts. RDKit FMCS was also run separately with
bond-first, element and exact-order options, and a two-second timeout. Matching
counts and a valid query do not prove equivalent semantics for every graph or
all options; one independent FMCS can time out or itself be incomplete.

## Results

| Set | Count agreement | Valid returned queries and count agreement | Same count as completed RDKit | Median paired oxidane/chematic time ratio |
| --- | ---: | ---: | ---: | ---: |
| Adjacent | 40/40 | 39/40 | 39/39 checked | 0.815 |
| Cross | 28/30 | 28/30 | 28/28 checked | 0.789 |

The two excluded cross pairs contain no common bond: oxidane returns no
bond-core whereas chematic returns one shared atom. On adjacent pair 4, the
reported sizes agree but oxidane's emitted SMARTS did not match either input
under RDKit; RDKit FMCS also timed out on this pair. The failure could be in
SMARTS generation, matching semantics or the underlying result, and its cause
was not isolated. It is excluded from the timing summary. Both engines
reported completed searches on all normalized pairs with a bond core; the
no-bond returns are separately recorded. RDKit timed out on 1/40 adjacent
pairs and none of the cross pairs.

The ratio is calculated per retained pair from the median of its three search
times, then the median across pairs; below 1 favors oxidane. That corresponds
to roughly 1.23× and 1.27× in these samples, not the planned 1.5× hard-input
threshold. Many runs take under a millisecond, and API boundaries differ, so
these timings are sensitive to scheduling and setup. Worst retained per-pair
medians were 2.63 ms vs 0.97 ms on adjacent and 8.33 ms vs 10.11 ms on cross
(chematic vs oxidane). The combined process peak RSS was 6,701,056 bytes and
6,094,848 bytes respectively; because each process contains both libraries,
these are not separate per-engine memory measurements.

A diagnostic pass on the **unnormalized** adjacent inputs produced different
atom/bond counts on 8/40 pairs; the same selected pairs had count agreement
after RDKit normalization. This does not identify the cause of the original
differences. That raw pass had one repetition and no independent query check,
so its timing is not used for a performance conclusion.

## Decision

The adoption gate remains open. This preflight does not establish the planned
1.5× median speedup on a difficult corpus, per-engine peak memory, worst-case
behavior or full correctness under all matching options. Investigate the
failed oxidane query and raw-input differences, validate mappings with the
existing verifier, then benchmark a pinned hard workload with separate memory
measurements. No McSplit implementation or default change is introduced here.

## Reproduction

The checked-in scripts and JSONL files include each run, SMARTS, RDKit
validation, FMCS count results and the derived summary. The normalized input
hashes are `21a08f491983ce99bca082d794c84c1af7ef2a2497cc0eb32ece175dedc25c68`
(adjacent) and `0a079ef59673df9b1db36396c3df02b2d0ce443c3c313d59998a5d4ce6bc3177`
(cross); raw adjacent is
`6fa9df5335289afd091fdbc38654f4cb1725952084a53c2d407402a275b0161e`.
From the repository root with RDKit 2025.09.3 installed:

```sh
python3 scripts/benchmarks/mcs_oxidane/select_inputs.py adjacent /tmp/mcs-adjacent.smi
python3 scripts/benchmarks/mcs_oxidane/select_inputs.py cross /tmp/mcs-cross.smi
cargo build --release --locked --manifest-path scripts/benchmarks/mcs_oxidane/Cargo.toml
scripts/benchmarks/mcs_oxidane/target/release/chematic-mcs-oxidane-benchmark /tmp/mcs-adjacent.smi 40 3 500 > /tmp/adjacent.jsonl
scripts/benchmarks/mcs_oxidane/target/release/chematic-mcs-oxidane-benchmark /tmp/mcs-cross.smi 30 3 500 > /tmp/cross.jsonl
python3 scripts/benchmarks/mcs_oxidane/verify_queries.py /tmp/mcs-adjacent.smi /tmp/adjacent.jsonl /tmp/adjacent-query-check.jsonl
python3 scripts/benchmarks/mcs_oxidane/check_rdkit.py /tmp/mcs-adjacent.smi /tmp/adjacent-rdkit.jsonl
```

Use the analogous `cross` commands and `raw-adjacent` selection to reproduce
the remaining records. RSS was observed separately with macOS `/usr/bin/time
-l`; scheduling and hardware affect timings. The measured runner's source
SHA-256 is `4bb8e958ea5d8057117da60c1b5b1ab73e2047534312cdf890192b6975060afc`.
