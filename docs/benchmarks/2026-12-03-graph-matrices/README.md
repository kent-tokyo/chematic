# Graph matrix benchmarks

Baseline `e677c1d885eb4869c85af5961be01393f09f7525`, candidate `13b97b76ce885a0651bb149ab7fd161837dd6440`. CPython 3.12.13 on macOS 27.0.1 arm64. Both were built as release wheels. Baseline wheel SHA-256 `3e0f002cfc226e1ffd48a8cdfe90e171095d46f5313afbc9736b3ece05d73170`; candidate wheel SHA-256 `e230fe829b887697de68fb55bab6742e60e3f1e4547651f568f2544c80895c41`.

Each corpus includes the first 31 molecules with at least 50 atoms accepted by both checked matrix APIs. Chain inputs have 8, 128, 256, 512 and 1024 atoms. Each process takes the median of three timings. Twenty fresh-process pairs alternate baseline and candidate order. The 95% intervals use 10,000 bootstrap resamples of paired speedup medians. All matrices in each pair have identical byte hashes and dimensions. The fixtures are hashed as `1c47371dcbe37f4e0a141bf545b72bf238de2761fa3894fa251a552d84728d3e` (ChEMBL) and `1d9fa413f33c4d2e2f2da9742cdbd7ce8f39d33b0b9fd78ce012a0b7f24e031d` (NCI).

Warm measurements reuse each molecule after one matrix calculation. The candidate caches sanitized graph preparation but computes a fresh owning matrix for every call, including `force=True`. Cold measurements construct new molecules outside each timed region, so the timed section includes the first graph preparation. See `warm.json` and `cold.json` for paired measurements. Commands use `python scripts/benchmarks/bench_graph_matrices_paired.py BASELINE_SITE CANDIDATE_SITE --blocks 20 --output warm.json` and the same command with `--cold --output cold.json`. The directories contain extracted release wheels.

| Case | Operation | Warm speedup (95% interval) | Cold speedup (95% interval) |
| --- | --- | ---: | ---: |
| chain8 | adjacency | 5.20x (4.82–5.41) | 1.45x (1.42–1.59) |
| chain8 | distance | 4.35x (4.11–4.59) | 1.48x (1.40–1.65) |
| chain8 | weighted | 4.21x (4.01–4.63) | 1.41x (1.32–1.52) |
| chain128 | adjacency | 40.57x (40.01–41.68) | 14.19x (14.01–14.52) |
| chain128 | distance | 9.76x (9.59–9.79) | 7.64x (7.47–7.72) |
| chain128 | weighted | 9.62x (9.51–9.66) | 7.58x (7.50–7.66) |
| chain256 | adjacency | 72.44x (71.47–73.80) | 26.70x (25.74–27.56) |
| chain256 | distance | 13.26x (13.18–13.31) | 11.48x (11.37–11.52) |
| chain256 | weighted | 13.16x (13.03–13.22) | 11.46x (11.38–11.54) |
| chain512 | adjacency | 60.23x (58.47–61.24) | 31.68x (31.44–32.51) |
| chain512 | distance | 22.44x (22.37–22.47) | 20.00x (19.94–20.06) |
| chain512 | weighted | 22.42x (22.29–22.54) | 19.95x (19.88–20.03) |
| chain1024 | adjacency | 104.54x (104.00–104.91) | 56.42x (55.84–57.11) |
| chain1024 | distance | 40.64x (40.53–40.72) | 37.74x (37.44–37.83) |
| chain1024 | weighted | 40.72x (40.50–40.77) | 37.63x (37.51–37.70) |
| chembl | adjacency | 74.34x (73.04–74.87) | 6.23x (6.18–6.31) |
| chembl | distance | 14.08x (13.99–14.19) | 5.46x (5.41–5.50) |
| chembl | weighted | 7.22x (7.12–7.28) | 4.07x (4.04–4.09) |
| nci | adjacency | 61.93x (61.08–63.27) | 4.35x (4.32–4.42) |
| nci | distance | 9.86x (9.78–9.94) | 3.49x (3.45–3.51) |
| nci | weighted | 8.82x (8.77–8.88) | 3.40x (3.38–3.43) |

Every warm interval lower bound exceeds 4x. Initial calls on the NCI subset improve by 3.49x for unweighted and 3.40x for weighted distance, and 8-atom initial calls improve by 1.41–1.48x. These workloads do not reach 4x on first use. Results are specific to this host and input.

For a 1024-atom single-bond chain, a separate single-process macOS peak-RSS observation measured baseline/candidate increases of 60.8/12.6 MiB for adjacency, 64.9/16.5 MiB for unweighted distance and 72.9/16.6 MiB for weighted distance. These process high-water differences vary with allocator behavior; cached graph models remain in memory for the lifetime of their molecule. The reproducible observation script is `scripts/benchmarks/bench_graph_memory.py`.

A separate differential pass over the first 1,000 rows of each fixture compared byte hashes, shapes and dtypes for five matrix configurations. All 10,000 matrices matched, with no errors. See `scripts/benchmarks/check_graph_matrices_corpus.py`.
