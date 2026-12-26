# Bounded optimized conformer batch scaling

This follow-up uses the same first 128 previously exposed NCI comparison
inputs as the [unoptimized batch measurement](../2026-12-19-conformer-batch-scaling/README.md).
It is neither an independent holdout nor a comparison with other libraries.
The input SHA-256 is `16ee44cbc738b51753f1b92f7d62f8e5b4e8c85fe0a1d0efd0913367ce5dfcc5`.

Each call parses the SMILES, adds explicit hydrogens, and makes 10 embedding
attempts per input with seed 42, one embedding retry, MMFF94 bond/angle with
UFF fallback, a maximum of 200 force-field iterations and symmetric RMSD
pruning at 0.5 Å. The torsion and out-of-plane force-field gates are disabled:
this is not full MMFF94. No timeouts are set. The result does not report
optimizer convergence and this benchmark does not establish geometry quality.
The bounded symmetry search reports an error per molecule if it cannot complete
exactly within its limits; it does not silently switch to fixed-index RMSD.
Failed molecules' generated attempts are not returned, so attempt totals cover
only molecules for which an ensemble result was returned.

The timer includes input parsing, thread-pool creation, generation, minimization,
pruning and Python result construction; it excludes imports, input loading and
hashing. Each run uses a fresh process, with three alternating 1/8 and 8/1
pairs, no separate warmup, and OpenBLAS/OMP thread counts set to 1. Peak RSS is
the lifetime maximum for the entire child process, including Python imports.
The result digest includes coordinates, symbols, selected provenance,
termination, per-attempt successes and failure stages, and per-molecule errors;
it excludes timing and detailed diagnostic data for failed attempts. Matching
digests are evidence for this build, input and machine, not cross-platform
reproducibility.

To reproduce with the candidate wheel installed:

```sh
python measure.py --rounds 3 --source-revision REVISION \
  --wheel-sha256 WHEEL_SHA256 --build-profile release > results.json
```

The script records those provenance strings but does not independently verify
that the installed binary came from the stated revision or wheel. Errors and
per-case summaries are retained in the output; time and throughput comparisons
are meaningful only alongside the success and pruning counts.

## Observed results

The measured wheel was built from commit
`44dd1245ae31731babc93760242e0c307545bfe2` with the workspace release profile
(`opt-level=3`, LTO, one codegen unit), rustc 1.100.0 and maturin 1.13.3.
The unreleased CPython 3.13 wheel identifies as 1.3.9; its SHA-256 was
`2d6b00f685a398569ad9af9be2b1785840378a8eb31e757d68537bc79281058c`.
The installed native extension matched the wheel's extension SHA-256
`0be3b721a7b4dcafbb64c21e4a17e243ac04f3d6ca332958c6b9adca4493cd13`.
The command accidentally supplied an invalid short source-revision argument.
After the run, `results.json` was corrected to the verified checkout HEAD and
retains the original argument and a correction note; the numerical observations
were not modified.

The machine was an Apple M4 with 16 GiB RAM, four performance cores and six
efficiency cores. CPU affinity, frequency and background load were not
controlled; one-minute load average was 6.51 before the run and 4.96 after it.
A separate build was running around this period. These conditions limit the
interpretation of the timing ratio.

| Threads | Times, seconds | Median | Process peak RSS range |
| ---: | --- | ---: | ---: |
| 1 | 13.886, 12.188, 12.165 | 12.188 s | 107.97–108.63 MB |
| 8 | 2.531, 2.488, 2.348 | 2.488 s | 112.82–121.93 MB |

The median ratio was **4.90×**, but this speed result must be read with the
outcomes: in every run, **115 of 128 molecules returned at least one conformer**
and 13 returned symmetry-search-limit errors. Thus the requested symmetric
pruning did not complete for 10.2% of this exposed sample. Among the returned
ensembles, all 1,150 recorded attempts succeeded, 633 were pruned as duplicates,
517 conformers were retained, and no attempt used UFF fallback. These counts
exclude the 13 failed molecules' generated attempts. All six recorded digests
matched. The individual case statuses and unrounded measurements are in
`results.json`.

The 13 limit errors are an unresolved usability and coverage problem. The
measurement does not meet a general success-rate target and does not measure
force-field convergence, experimental accuracy, or performance under matched
workloads across toolkits. No general speed or memory guarantee follows.
