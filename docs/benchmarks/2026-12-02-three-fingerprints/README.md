# Paired Python performance measurements

The baseline is a wheel built from `6bde462ca`, including PR #1445. The
candidate is a wheel built from `3f4af1eaa`. The wheel hashes, installed
package verification, corpus hashes, individual timing observations, output
digests, parse outcomes and bootstrap results are in [paired.json](paired.json).
The host was macOS arm64 with CPython 3.12.13 and `RAYON_NUM_THREADS=1`.

Each corpus uses its first 3,000 SMILES. Each arm runs in a fresh process,
and the order alternates over 20 pairs. Every operation receives newly parsed
molecules and includes conversion of all results to Python objects. Parsing
is timed separately. Each arm runs the three operations in the same order.
The candidate's MHFP cache starts empty in each process and is then shared by
successive molecules on the same thread. The cache holds at most 8,192
fragments per thread, each with at most 32 atoms and 64 bonds. This measurement
does not establish the same speedup for an isolated first molecule.

| Corpus | Operation | Baseline median | Candidate median | Paired ratio (95% bootstrap interval) |
| --- | --- | ---: | ---: | ---: |
| ChEMBL | 2D pharmacophore FP | 1,996.431 ms | 87.453 ms | 22.810 (22.762–22.889) |
| ChEMBL | Bertz CT | 362.085 ms | 114.633 ms | 3.161 (3.142–3.174) |
| ChEMBL | MHFP | 350.436 ms | 141.361 ms | 2.483 (2.473–2.489) |
| NCI | 2D pharmacophore FP | 246.525 ms | 8.335 ms | 29.609 (29.461–29.694) |
| NCI | Bertz CT | 137.554 ms | 58.065 ms | 2.370 (2.350–2.379) |
| NCI | MHFP | 188.217 ms | 89.637 ms | 2.090 (2.085–2.104) |

The interval is a 10,000-resample bootstrap interval for the median of the
paired baseline/candidate ratios. All parse outcomes and output digests match
in every pair. Median parse-inclusive times in milliseconds are respectively
2,005.419/96.672, 370.804/123.069, 358.772/150.158 for ChEMBL, and
251.215/13.064, 141.937/62.135, 192.342/94.009 for NCI, in the order above.
These values sum the separately measured parsing and operation durations.

Median process peak RSS for the combined three-operation workload was
approximately 76.8/80.5 MB for ChEMBL and 77.7/81.8 MB for NCI. These are
process-wide peaks, including Python, parsed molecules, output objects, and
the MHFP cache.

[Group baseline](group-baseline.jsonl) and [group candidate](group-candidate.jsonl)
contain one additional run of 2D fingerprint timing grouped by atom count
and feature count. Measurement uses an individual timer for each molecule.
The slowest 1% of molecules accounted for 43.3% of baseline ChEMBL time and
26.3% of baseline NCI time, compared with 6.3% and 6.4% respectively in the
candidate. Those single-run fractions include per-call timer overhead.

The full fixtures and eight extra inputs were compared separately, including
MHFP configurations (radius, hash count, seed) of (0, 0, 0), (0, 1, 9),
(1, 64, 13), (2, 128, 0), and (3, 16, 2). The combined per-input output
and exception hashes match between arms, as recorded in
[differential.json](differential.json). The counts include one error for
ChEMBL and two for NCI, including the deliberately empty input. This is
fixed-corpus evidence, not a claim about every molecule.

Reproduce the paired benchmark with:

```sh
python scripts/benchmarks/bench_three_fingerprints_paired.py \
  --baseline-site BASELINE_SITE --candidate-site CANDIDATE_SITE \
  --baseline-wheel BASELINE_WHEEL --candidate-wheel CANDIDATE_WHEEL \
  --baseline-revision 6bde462ca --candidate-revision 3f4af1eaa \
  --blocks 20 --output paired.json
```

Use CPython 3.12 and extract each wheel to its own site directory first.
The script verifies the installed Python modules and native extension against
the supplied wheels before running. The two supplementary scripts generate the
grouped timings and differential digests.
