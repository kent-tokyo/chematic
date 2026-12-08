# Similarity search near Tanimoto 0.99 without exact matches: chematic vs FPSim2

An external review asked for a comparison with FPSim2 at cutoffs near 0.99
that excludes exact matches, with the first query, later queries and index
construction timed separately. One GitHub-hosted `ubuntu-latest` runner
(4 vCPU, Linux x86-64, CPython 3.12), chematic built from `5029db24`
(this PR's first commit merged with `main`; version string 1.3.3), FPSim2
0.7.5 with RDKit 2026.9.3, run
[48035867723](https://github.com/kent-tokyo/chematic/actions/runs/48035867723).

**All three arms returned the same hit IDs for every query and cutoff.**

| Arm | Index build s | Load s | First query ms | Later queries, median / p95 ms: near 0.99 | near 0.95 | near 0.90 | random 0.99 | random 0.95 | random 0.90 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic, `population_sorted=True` (now the default) | 18.9 | — | **0.14** | **0.21** / 0.29 | **0.28** / 0.39 | **0.37** / 0.73 | **0.88** / 1.26 | 4.73 / 5.67 | 9.39 / 11.84 |
| chematic, `population_sorted=False` (previous default) | 18.8 | — | 0.31 | 0.29 / 0.41 | 0.48 / 0.97 | 0.83 / 3.06 | 3.83 / 5.35 | 40.97 / 41.97 | 41.86 / 42.75 |
| FPSim2 | 420.8 | 0.73 | 1.13 | 1.25 / 1.70 | 1.34 / 1.80 | 1.47 / 1.95 | 1.08 / 1.43 | **4.16** / 5.45 | **8.45** / 11.12 |

- **Near 0.99 (no exact match):** chematic's default layout is 6× faster than
  FPSim2 per query, and 1.2× at random queries with cutoff 0.99.
- **Lower cutoffs on random queries:** FPSim2 is 1.1× faster at 0.95 and 0.90.
- **Index build:** chematic builds from the SMILES list in 18.9 s; FPSim2's
  `create_db_file` takes 421 s (fingerprinting, sorting and writing HDF5),
  then 0.73 s to load. Different operations: chematic keeps the index in
  memory and has no file format to reload.
- **First query** of a fresh process: 0.14 ms vs 1.13 ms (median of 3).
- The sorted layout costs nothing measurable at build time (18.9 vs 18.8 s)
  and is faster for every query set here, so it is now the Python default
  (`PreparedFingerprintIndex.from_smiles(..., population_sorted=True)`).
  Earlier records measured the old default: the review's 0.60 ms vs 0.089 ms.

## Method

[`bench_similarity_near_threshold.py`](../../scripts/benchmarks/bench_similarity_near_threshold.py),
workflow `.github/workflows/similarity-near-threshold.yml`.

- Database: the first 1,000,000 SMILES of ChEMBL 36 `chemreps`
  (`chembl_36_chemreps.txt.gz`, SHA-256
  `f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4`) that
  RDKit and chematic's `rdkit_ecfp4` both accept (7 skipped).
- Queries, never in the database, from the next 200,000 accepted rows,
  chosen with a temporary FPSim2 index: **near**: best database score in
  [0.99, 1.0), so a 0.99 search has hits but no fingerprint-identical one
  (only 21 such molecules in the 200,000; mostly large peptides and
  macrocycles, median 1–3 hits); **random**: the first 50 rows without a
  score-1.0 hit (median 0 hits at these cutoffs). Listed in
  [`results/queries.json`](results/queries.json).
- Fingerprint: 2,048-bit radius-2 Morgan (`rdkit_ecfp4`; FPSim2 `Morgan`
  radius 2). All hits returned, one thread
  (`search_threshold(q, c, k=len(db))`, `similarity(q, c, n_workers=1)`).
- Each arm runs in a fresh process, arm order rotated over 3 blocks; every
  query at every cutoff once per block (63 near and 150 random calls per
  cutoff and arm). Query time includes query fingerprinting and building the
  Python result list.
- The first query of each process is a near query at 0.99 (near rows 0, 7
  and 14 in blocks 0–2, the same for every arm of a block); it is timed
  separately and repeated in the later set.
- Results: [`summary.json`](results/summary.json), Markdown table
  [`table.md`](results/table.md), per-call raw data `raw.json.gz`.

Limits: one shared runner type and one corpus; FPSim2 compares in float32
and chematic in float64, which could differ at a cutoff boundary (no case
here). The near set is small (21) and skewed to large molecules; whole-index
peak RSS was 572 MB for chematic and 1.37 GB for FPSim2, including building.
