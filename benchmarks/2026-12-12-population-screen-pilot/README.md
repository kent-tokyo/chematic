# Population-screen pilot (2026-12-12)

This one-process Apple M4 macOS arm64 pilot exercises #2002 using a local
**debug** CPython 3.13 wheel (SHA-256
`8cb9421a4f3a35379b93f8517560e939f4843e86c65402843cda27c33fc3fc2f`).
It is not a published-wheel result, FPSim2 comparison or a 10-million-entry
run. The full input is the repository's 10,000-row RDKit-JS corpus, SHA-256
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
All rows indexed; 20 evenly spaced input rows were queries. `RAYON_NUM_THREADS`
and `OMP_NUM_THREADS` were 1; CPU affinity was not controlled.

The table reports the **population-screen upper bound**, before exact
intersection tests, not physical memory reads or hits. Medians and ranges are
across the 20 queries. Search latency is across 60 samples per threshold: each
query was repeated three times, with no separate warm-up. It includes Python
query fingerprinting and result conversion. Index construction is excluded.

| Threshold | Median candidate bound | Candidate range | Median hits | Query median (ms) | Query p95 (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.7 | 4563.5 | 220–5214 | 2 | 0.898 | 1.066 |
| 0.9 | 1438.5 | 41–1747 | 1 | 0.369 | 0.475 |
| 1.0 | 158.5 | 28–308 | 1 | 0.117 | 0.208 |

Build took 1349.664 ms; whole-process peak RSS was 64,471,040 bytes. All
three repetitions returned the same ordered IDs and scores, and every hit
count was at most its candidate bound. Full query IDs, hit lists, samples and
configuration are in `result.json.gz`. The benchmark uses in-memory index
searches and provides no independent chemical correctness oracle.

Run `scripts/benchmarks/bench_population_screen.py` with the candidate wheel
installed and record the wheel hash and host separately. Results from this
short debug-wheel run should not be generalized to other hosts or data sizes.
