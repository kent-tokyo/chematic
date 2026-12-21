# Low-threshold top-k screening

This experiment compares source builds with and without the search change on
one million prepared PubChem SMILES. The primary query set has ten molecules
from the index and ten outside it. The second set has 100 index members and
the same ten outside queries. The input query files are in
`validation/benchmark_inputs/`; the full corpus is identified by its SHA-256 in
each result. Do not substitute a different dataset without recording its hash.

Each version uses the same release compiler settings and one thread. A fresh
process constructs the index, warms each query once, and records three timed
repetitions at each threshold. The reported summary is the median of the
three process medians, and p95 is the median of the three per-process p95s.
The process samples within a query are correlated. The original 20-query runs
were grouped by build rather than interleaved; the 110-query runs interleaved
builds. OS page cache and other machine load were not controlled. The outcome establishes only performance
on these query sets; it does not establish a general speedup or cold-start
performance. The exact per-query IDs and scores are recorded for comparison,
not as an independent chemical correctness oracle.

Run `scripts/benchmarks/bench_topk_snapshot.py` with `--dataset` pointing to a
directory containing `db.smi` and one of the checked-in query files renamed to
`queries.json`. Set `RAYON_NUM_THREADS=1` and `OMP_NUM_THREADS=1`, run each
candidate in fresh processes in alternating order, and use a new `--output`
path for every run. The script refuses to overwrite an output and verifies the
input hashes again after the run.

The first proposed change disabled adaptive screening for every threshold
below 0.4. It was rejected after the second query set showed a severe slowdown
for indexed queries. Its raw results and the limitations of the exploratory
additional run are preserved in the result file. The final candidate first
checks for an exact fingerprint, retaining adaptive screening when one is
present; it is still a heuristic and must be re-evaluated on other data and
hardware.

The measured candidate predates extraction of the same strategy decision into
an inline helper for the refactor budget. Result correctness was retested after
extraction; the final source's performance was not remeasured.
