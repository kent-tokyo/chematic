# MCS connected-bond upper bound

Bond-first search can exclude source edges while keeping their endpoints for
other paths. This change counts the edges in the still-reachable component as
an upper bound, preserving ties on atom count. Traversal stops as soon as that
bound can tie or beat the current best.

## Correctness

`cargo test -p chematic-smarts --lib` passed 293 tests, including a direct
reachability test with a cycle, an excluded bridge, an alternate path, and a
tie. With the candidate wheel, `scripts/validation/validate_mcs_exhaustive.py
--objective bonds` passed 1,560/1,560 cases against an independent enumeration
of connected subgraphs. The development fixtures are small nonaromatic graphs,
including disconnected and multi-input cases and charge/isotope settings;
this is not an exhaustive proof for all molecules or comparator options.

## Paired timings

The 29 IDs in `measure.py` were selected after inspecting the previously
exposed 64-row development corpus. They are not a held-out sample and were
selected for difficult or measurable runtimes. Both wheels were local debug
builds, not release wheels: baseline is `90808c9a` (PR #1584); candidate is
that commit plus this change. Host: macOS 27.0.1 arm64, CPython 3.13.6,
Rust 1.100.0; RDKit 2025.09.3 was installed for the separate correctness test.
The SHA-256 hashes of the loaded native extensions were:

- baseline `48b8c0f6b2894b22b0b44d57a081a3a820e547166b5ac0470aec6b9f87acd81e`
- candidate `5b1c823ebd127253ef537b1129313b753affe1289ca831011473e8b9c726a886`

Each process ran all 29 cases once, with process order baseline/candidate,
candidate/baseline, baseline/candidate. Molecule parsing was outside the timer;
input view preparation, search and SMARTS generation were inside. Each search
had a 2,000 ms limit. The six JSON files contain all individual results and
extension hashes. All completed and returned identical SMARTS across runs.

The three sums were 3.392, 3.415 and 3.405 seconds for baseline, and 2.430,
2.435 and 2.435 seconds for candidate. The median of per-case ratios of the
three-run medians (baseline/candidate) was 1.379. Twenty cases improved by
more than 10%, while four became more than 10% slower. This selected, single
host, debug-build measurement does not predict general or release performance.

To reproduce, build and extract separate wheels for baseline and candidate,
then from the repository root run `PYTHONPATH=<wheel-site> python3
benchmarks/2026-12-05-mcs-bond-reach/measure.py <output.json>` in the process
order above. Verify the recorded extension hashes correspond to the wheels
under test.
