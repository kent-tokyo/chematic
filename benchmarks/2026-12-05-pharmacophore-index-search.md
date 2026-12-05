# Versioned pharmacophore index search on the same fingerprints

This measures search over identical precomputed chematic 2D v2 pharmacophore bits, not RDKit pharmacophore generation. The candidate is a local macOS arm64 CPython 3.12.13 source wheel from the #1564 branch, built in release mode with LTO disabled. The RDKit comparison is the macOS arm64 RDKit 2026.09.3 wheel. Wheel SHA-256 values, each call duration, sample exclusions and per-query mismatch information are in [results.json](2026-12-05-pharmacophore-index-search/results.json). The check verifies the loaded native modules and Python index module against wheel bytes, not every transitive library selected by the loader.

From the fixed rdkit-js 10k corpus, `random.Random(20261207)` sampled 3,000 rows. Six structures with more than 100 parsed atoms were excluded. The remaining 2,994 records had 2,259 distinct fingerprints. Thirty **nonzero** query fingerprints were selected from those same indexed records with seed 20261208; queries are therefore not independent of the database. Each arm returned the top 20, with ties ordered by input index. All 150 paired query results across five rounds agreed in index and score to 1e-15.

On this one host, the median of 150 calls was **0.115 ms** for the Python `PharmacophoreFingerprintIndex.search` and **0.488 ms** for RDKit `BulkTanimotoSimilarity` followed by `heapq.nsmallest` in Python. Both used precomputed bit vectors; order was alternated and two queries were warmed up. These are single-process local measurements, not general throughput or physical-quality evidence. The two setup measurements are separate and not equivalent: chematic constructs an index from already-created record objects, while RDKit constructs its bit vectors from packed bytes. Their observed times were approximately 0.118 ms and 5.90 ms respectively and should not be used as a direct speed comparison.

Zero-query fingerprints are excluded because chematic returns 1.0 for two all-zero vectors, whereas RDKit returns 0.0. The index intentionally retains chematic's existing convention; applications migrating RDKit results should account for this difference. This sampled corpus has been used for earlier development, and RDKit's own pharmacophore fingerprint generator is not exercised.

Run with both wheels extracted into separate import directories and NumPy installed for RDKit:

```sh
PYTHONPATH=/path/to/chematic-site:/path/to/rdkit-site:/path/to/numpy-site \
  python scripts/benchmarks/pharmacophore_record_index_compare.py \
  --candidate-wheel /path/to/chematic.whl --rdkit-wheel /path/to/rdkit.whl \
  --output /tmp/pharmacophore-index-results.json
```

The wheel used here was built from the #1564 code with local documentation and test changes before the final benchmark-record commit. These additions do not alter search behavior. The source wheel is not a published release. A browser, Linux x86-64, different hardware and production-sized stores were not timed.
