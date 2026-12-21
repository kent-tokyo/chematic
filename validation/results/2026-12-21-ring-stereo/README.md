# Ring-coupled 3D stereo recovery

The baseline is PR head `aa1f2ea0c067bd89989e700dbf23ebad053c8c4a`;
the candidate adds the ring-coupled fallback in this PR. Both native probes
were built locally with Rust 1.100.0 on macOS arm64, `CARGO_INCREMENTAL=0`,
`CARGO_PROFILE_DEV_DEBUG=0`, and the same Cargo feature defaults. The scripts
use the toolkit-free isomer referee and isolate native conversions per record.
These results are not measurements of the published 1.3.10 wheel.

## CIP Validation Suite

The same hashed first 300 input records and referee model as the adjacent
`2026-12-21-coupled-stereo` report were used. Twenty-four source records were
outside the referee model and are excluded; the remaining 276 records produce
552 conditions across original and permuted atom order. The earlier candidate
file in that report is the baseline. Of the 552 conditions, 506 remained
correct, 12 changed from stereo loss to correct and 34 remained stereo loss.
There were no new inversions, false assignments, constitution changes,
timeouts, or incomparable results. VS207 and VS286 improve in only one input
order each, so atom-order invariance is not established for those cases. The
five fully improved structures VS226, VS280, VS296, VS297 and VS298 have
V2000/V3000 fixtures in both orders. This is a development set, not a holdout.

## PDB-derived repository corpora

Each `pdb-*.jsonl` contains the source path, SHA-256, timeout and per-record
baseline/candidate classifications produced by `compare_native_sdf.py`. The
existing 2026-v1 set had 300/300 correct in both builds; 2026-v2 had 298/300
correct in both (one stereo loss, one false assignment); and 2016-v7 had
297/300 correct in both (one stereo loss, two false assignments). All 900
records completed, without new errors or regressions. These repository corpora
were available during development and are not claimed as independent holdouts.

## Timing and limitation

`timings.json` records four interleaved baseline/candidate/candidate/baseline
processes using `benchmark_3d_sdf.py` and the 2026-v1 corpus. The two local
CPython 3.13.6 debug wheels used the same build options, thread defaults and
warm file cache. Output hashes match. Baseline totals were 589.6 and 590.5 ms;
candidate totals were 653.1 and 650.9 ms, about 10% slower in this small
sample. Medians were 1.034 ms vs 1.097–1.098 ms; p95 values were 4.67–4.82 ms
vs 4.83–4.86 ms. This non-release single-host measurement exposes overhead,
not a general performance claim. A broader release-build comparison and
independent, previously unused stereo data remain necessary.
