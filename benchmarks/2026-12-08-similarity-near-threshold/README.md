# Similarity search near Tanimoto 0.99 without exact matches: chematic vs FPSim2

Method (results are added by the workflow run):
[`bench_similarity_near_threshold.py`](../../scripts/benchmarks/bench_similarity_near_threshold.py),
run by `.github/workflows/similarity-near-threshold.yml` on `ubuntu-latest`.

- Database: the first 1,000,000 SMILES of ChEMBL 36 `chemreps` that RDKit
  2026.9.3 and chematic's `rdkit_ecfp4` both accept.
- Queries (never in the database), from the next accepted rows:
  `near`: 50 molecules whose best database score is in [0.99, 1.0), so the
  0.99 search has hits but no fingerprint-identical one; `random`: the first
  50 molecules without a score-1.0 hit.
- Cutoffs 0.90, 0.95, 0.99; all hits returned; one thread.
- Arms, each in a fresh process, order rotated over 3 blocks:
  chematic `PreparedFingerprintIndex` with `population_sorted=False`
  (the earlier default), with `population_sorted=True`, and FPSim2 0.7.5.
- Reported separately: index build (chematic: from the in-memory SMILES
  list; FPSim2: `create_db_file` to HDF5), index load (FPSim2 only), the
  first query of the process, and later queries (median and p95).
