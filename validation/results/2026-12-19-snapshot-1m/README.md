# PubChem 1M snapshot and similarity-search comparison

This is a local, cache-warm comparison on Apple M4 and macOS 27.2.1, not the
Linux 10-million-record release benchmark. The input and artifact hashes,
software versions, and CPU details are in `environment.json`. The database
contains the first 1,000,000 RDKit-readable CID-SMILES rows; 30 unreadable raw
rows were skipped. The source's first 10,050,000 SMILES rows have SHA-256
`7b52b7980ebc8764246489b8b40d5f88526376cdc5acbbce12089cdb8a5e2b47`.
The 20 queries are recorded in `queries.json`: ten from the first million and
ten from raw rows after ten million. The fingerprint is RDKit-compatible
Morgan radius 2, 2,048 bits, without chirality.

The exact reference uses RDKit 2025.09.3 fingerprints and integer popcounts,
not a tool's own output. All 20 queries have nonempty fingerprints. The
`reference-sha256.json` file records the intermediate popcount and
intersection arrays; regenerate them from the source with `prepare` and
`referee` in `scripts/benchmarks/bench_search_scale.py`. FPSim2 was 0.7.5.
An exactness failure includes a missing, extra, duplicate, or out-of-range ID.
Top-k comparison also checks rank and floating-point scores to `1e-12`.

The OS page cache was not dropped. Each index load is a fresh process with a
potentially warm file cache; load time does not include the import or a cold
storage read. The search timings cover fingerprinting the query and building
the Python return value. Reported p95s are over query observations, not
confidence intervals. The machine was shared, so small timing differences
should not be interpreted as conclusive.

## Snapshot size and restoration

| Snapshot | Rows | File bytes | Load median, seconds | Load range, seconds |
| --- | ---: | ---: | ---: | ---: |
| Public 1.3.9 legacy | 1,000,000 | 312,766,700 | 0.765 | 0.711–0.959 |
| Portable, before buffered decoding | 1,000,000 | 135,054,951 | 12.511 | 12.381–12.583 |
| Same portable file, buffered decoding | 1,000,000 | 135,054,951 | 0.243 | 0.241–0.258 |
| Same portable file, final candidate | 1,000,000 | 135,054,951 | 0.248 | 0.245–0.262 |
| FPSim2 HDF5 | 1,000,000 | 115,363,857 | 0.359 | 0.336–0.383 |

Each chematic load row is from three alternating fresh-process runs; FPSim2
load is from two. The final candidate was measured in a second alternating
series, alongside public and buffered builds. The portable file is 56.8% smaller than the public legacy
snapshot for this dataset. The portable reader's median fell 51.6-fold on
this warm-cache workload. The HDF5 file and the chematic files do not store
identical metadata; the size comparison is an operational measurement, not
an encoding-only benchmark. Building the FPSim2 index overlapped a Rust build;
its build time must not be compared directly with the isolated chematic builds.

The `topk-*.json` and `all-*.json` files are raw worker outputs, with builds
and query definitions alongside them. The Python files in
`scripts/benchmarks` reproduce the separate search and reference calculations.

## All hits: warm-cache latency

Median / p95 milliseconds across 20 queries and two fresh-process runs per arm.
Each tool returned exactly the reference hit IDs: zero missing, extra, duplicate
or out-of-range IDs at every threshold. FPSim2's scores are not compared here.

| Tool | 0.3 | 0.5 | 0.7 | 0.9 | 0.99 | 1.0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Public 1.3.9 | 5.178 / 6.229 | 4.575 / 4.932 | 0.321 / 0.386 | 0.107 / 0.160 | 0.021 / 0.029 | 0.018 / 0.023 |
| Final candidate | 5.110 / 5.654 | 4.517 / 4.963 | 0.325 / 0.394 | 0.108 / 0.161 | 0.022 / 0.029 | 0.018 / 0.030 |
| FPSim2 0.7.5 | 5.366 / 8.084 | 4.659 / 5.025 | 3.283 / 3.844 | 1.074 / 1.523 | 0.204 / 0.266 | 0.201 / 0.261 |

Median worker peak RSS was 418.1 MiB for the public wheel, 353.9 MiB for
the candidate and 392.3 MiB for FPSim2. These values include loading reference
arrays and grading, not just the search index.

## Top 10: warm-cache latency

Median / p95 milliseconds across 20 queries and three alternating fresh-process
runs per arm. All candidate IDs, ranks and scores matched the integer reference.
The middle row has buffered loading but uses the earlier search loop; the last
row additionally keeps the fixed threshold check outside that loop.

| Tool | 0.3 | 0.5 | 0.7 | 0.9 | 0.99 | 1.0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Public 1.3.9 | 5.693 / 6.184 | 5.001 / 5.743 | 0.348 / 0.439 | 0.123 / 0.186 | 0.025 / 0.042 | 0.020 / 0.036 |
| Buffered, earlier search loop | 6.752 / 8.836 | 1.249 / 1.776 | 0.662 / 0.812 | 0.222 / 0.335 | 0.040 / 0.057 | 0.021 / 0.039 |
| Final candidate | 6.661 / 8.601 | 1.022 / 1.581 | 0.345 / 0.405 | 0.111 / 0.174 | 0.025 / 0.036 | 0.020 / 0.035 |

At 0.3 the final top-k median is slower than the public wheel in this test;
at 0.5 it is faster. The high-threshold loop change restores near-public
latency for this sample. Neither this sample nor its small repetition count
establishes a general speed advantage or the ten-million-row goals.
