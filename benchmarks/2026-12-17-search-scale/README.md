# Similarity search at 1M and 10M rows: chematic, FPSim2 and RDKit

GitHub Actions run [50052068642](https://github.com/kent-tokyo/chematic/actions/runs/50052068642)
(workflow `.github/workflows/search-scale.yml`, script
`scripts/benchmarks/bench_search_scale.py`), 2026-12-17. One `ubuntu-latest`
hosted runner per size: Linux x86-64, 4 vCPUs, CPython 3.12.

- **Tools:** chematic built from commit `048a2959` (main after 1.3.8; reports
  version 1.3.8), FPSim2 0.7.5 and RDKit 2026.09.3 (pinned in
  `.github/requirements/maturin-fpsim2.txt`).
- **Data:** the first 1,000,000 or 10,000,000 RDKit-readable rows of PubChem
  `CID-SMILES` (prefix sha256 `7b52b798…`; 30 and 215 unreadable rows were
  skipped). 2048-bit Morgan radius 2: chematic profile `rdkit_ecfp4`, FPSim2
  `Morgan {radius: 2, fpSize: 2048}`, RDKit `GetMorganGenerator`.
- **Queries:** 20 per size. Ten are database rows at evenly spaced positions.
  Ten are readable rows after line 10,000,000, every 1,000th row, so they are
  never in either database. The thresholds are 0.3, 0.5, 0.7, 0.9, 0.99 and
  1.0, and every hit is returned.
- **Exactness:** every hit list was compared with an exact referee that uses
  NumPy integer popcounts of RDKit's bits. A row is a hit when
  `c * 100 >= T * (a + b - c)`; there is no floating point.

## Results

**All three tools returned exactly the referee's hit IDs at every threshold, on
both sizes: 0 missing and 0 extra.**

### Warm single-thread latency

This is the median time per query in ms, with the p95 in parentheses. Each
time covers query fingerprinting, the search and building the Python result.

| Rows | Tool | 0.3 | 0.5 | 0.7 | 0.9 | 0.99 | 1.0 |
|---|---|---:|---:|---:|---:|---:|---:|
| 1M | chematic | 8.58 (11.03) | 7.42 (8.08) | 0.41 (0.52) | 0.13 (0.22) | 0.03 (0.06) | 0.03 (0.04) |
| 1M | FPSim2 | 11.72 (15.95) | 10.20 (10.98) | 7.05 (8.35) | 2.30 (3.38) | 0.40 (0.54) | 0.42 (0.55) |
| 1M | RDKit Bulk | 209 (221) | 203 (213) | 207 (216) | 202 (211) | 203 (213) | 208 (216) |
| 10M | chematic | 330 (376) | 317 (324) | 18.75 (19.30) | 7.22 (8.54) | 0.74 (0.94) | 0.58 (0.83) |
| 10M | FPSim2 | 432 (669) | 411 (431) | 350 (365) | 141 (166) | 14.29 (17.27) | 14.14 (17.24) |
| 10M | RDKit Bulk | 2,125 (2,147) | 2,091 (2,127) | 2,089 (2,112) | 2,089 (2,101) | 2,077 (2,102) | 2,047 (2,099) |

At 10M rows, the median number of hits per query is 2,414 at 0.3, 32 at 0.5, 5
at 0.7, and 1 at 0.9, 0.99 and 1.0.

### Index build, cold first answer and memory

| Rows | Tool | Index build s | Index file MB | Cold first answer s | Peak RSS GiB |
|---|---|---:|---:|---:|---:|
| 1M | chematic | 6.7 (4 threads) | 313 | 1.94 | 0.38 |
| 1M | FPSim2 | 97.2 (1 process) | 115 | 1.06 | 0.36 |
| 1M | RDKit | none (fingerprints in memory) | — | 68.9 | 0.57 |
| 10M | chematic | 110.0 (4 threads) | 3,241 | 23.47 | 3.52 |
| 10M | FPSim2 | 2,461.3 (1 process) | 1,313 | 13.43 | 2.89 |
| 10M | RDKit | none | — | 1,420 | 5.17 |

- **Cold first answer:** measured from process start, before `import`, through
  index load and the first query at 0.7. Before each fresh worker the page
  cache was dropped (`echo 3 > /proc/sys/vm/drop_caches`).
- **RDKit's cold path:** RDKit has no on-disk index, so this includes parsing
  and fingerprinting the database.
- **Peak RSS:** `ru_maxrss` of the search worker.
- **Index build:** chematic's build includes `save_snapshot`. FPSim2's
  `create_db_file` also sorts the file by popcount.

### Threads: total seconds for all 20 queries

| Rows | Threshold | chematic 1 / 2 / 4 threads | FPSim2 1 / 2 / 4 workers |
|---|---:|---:|---:|
| 1M | 0.3 | 0.169 / 0.104 / 0.077 | 0.221 / 0.142 / 0.132 |
| 1M | 0.7 | 0.008 / 0.004 / 0.006 | 0.136 / 0.078 / 0.081 |
| 10M | 0.3 | 6.67 / 3.44 / 2.16 | 8.69 / 4.36 / 2.87 |
| 10M | 0.5 | 6.12 / 3.08 / 2.01 | 8.11 / 4.05 / 2.78 |
| 10M | 0.7 | 0.336 / 0.176 / 0.120 | 6.28 / 3.17 / 2.09 |
| 10M | 0.9 | 0.128 / 0.069 / 0.048 | 2.42 / 1.26 / 0.83 |
| 10M | 0.99 | 0.014 / 0.007 / 0.005 | 0.257 / 0.146 / 0.107 |

- **chematic:** one `search_threshold_batch(threads=n)` call, which runs
  queries in parallel.
- **FPSim2:** `similarity(n_workers=n)` per query, which parallelises within
  one query.
- **Not measured:** 8 and 16 threads, because the hosted runner has 4 vCPUs.

## VerifiedSnapshot read selection (Rust)

The job `auto-select` ran `verified_snapshot_access_bench` on 1M PubChem rows
with ECFP4, 100 queries, k = 10 and one repeat. The table gives the median ms.
`cand%` is the median share of rows that pass the popcount screen; for batches
it is the share in the union over all queries.

| Single query | scan | Auto | Sequential | Candidates | cand% | Auto chose |
|---|---:|---:|---:|---:|---:|---|
| 0.3 | 176.6 | 33.7 | 33.5 | 44.3 | 97.8 | Sequential 80, Candidates 20 |
| 0.5 | 176.1 | 33.7 | 31.2 | 37.3 | 69.2 | Candidates 83, Sequential 17 |
| 0.7 | 174.3 | 27.6 | 24.5 | 27.9 | 23.8 | Candidates 100 |
| 0.9 | 171.9 | 16.5 | 21.0 | 16.7 | 5.5 | Candidates 100 |
| 0.99 | 170.0 | 6.3 | 19.9 | 6.3 | 1.1 | Candidates 100 |

| Batch of 100 | scan | Auto | Sequential | Candidates | union% | Auto chose |
|---|---:|---:|---:|---:|---:|---|
| 0.3 | 921 | 751 | 752 | 763 | 100.0 | Sequential |
| 0.7 | 499 | 259 | 257 | 268 | 99.9 | Sequential |
| 0.9 | 358 | 97.6 | 98.2 | 108.0 | 98.9 | Sequential |
| 0.99 | 292 | 40.9 | 38.7 | 40.9 | 55.1 | Candidates |

- **Rule:** Auto reads sequentially when at least 90% of rows are candidates.
- **Batches:** Auto was within 6% of the faster policy in every row.
- **Single queries, 0.5 and 0.7:** Sequential was 8–13% faster even though
  only 24–69% of rows were candidates. A lower switch point for single queries
  is a possible tuning; it was not changed here.
- **Correctness:** all policies returned the same results as the sequential
  scan, which the bench asserts.

## Limits

- **Hosts:** one hosted-runner host per size, with no repeat on a second host.
  Each chematic and FPSim2 arm ran two blocks, and RDKit ran one.
- **Queries:** 20 queries from PubChem order, so the median hit counts are
  small at high thresholds.
- **Fingerprint:** Morgan-2048 only. Other fingerprints, other
  sort orders and other similarity measures were not measured.
- **chematic memory and cold start:** at 10M rows chematic's snapshot is 2.5×
  larger than FPSim2's compressed HDF5, and its cold first answer is slower
  (23.5 s against 13.4 s). Its peak RSS is also higher (3.52 against 2.89 GiB).
