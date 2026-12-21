# Segmented batch search: local synthetic measurement

On macOS arm64, CPython 3.13.6 and a local debug Python build, we compared ten
individual `search` calls with one `search_many` call. One 25,000-row portable
ECFP4 snapshot was used as all four logical segments (100,000 logical rows).
The snapshot repeated ten SMILES 2,500 times; this is not a diverse 100,000
molecule corpus or a comparison against FPSim2. Six pairs of runs alternated
order, with the page cache not cleared. Threshold was 0.7 and top-k was 10.
The median total was 598.0 ms for separate calls and 187.8 ms for the batch.
All per-query IDs, ordering and scores matched byte-for-byte after JSON
serialization. Results and hashes are in `results.json`. This shows the cost
of repeated copy and verification on this small local input, not a cold-cache,
release-build or million-record throughput claim.

The snapshot was generated from the following deterministic sequence:

```python
import chematic
seed = ["C", "CC", "CCO", "CCN", "c1ccccc1", "O=C=O", "CC(=O)O",
        "F[C@H](Cl)Br", "N", "COC"]
index = chematic.PreparedFingerprintIndex.from_smiles(seed * 2500, fp="ecfp4", threads=4)
index.save_snapshot("segment.idx")
```

Run `scripts/benchmarks/bench_segmented_batch.py` with that path, 25,000 rows,
four segments and the same ten strings as `--queries`. It alternates the
execution order, checks output hashes and checks free disk against the initial
file size plus a configured reserve before each copy. This is not a filesystem
reservation; concurrent writes or a growing source can still exhaust space.
File and output hashes are included in the result; changing the producer
version can change the file hash. Use an independently selected corpus and release builds before drawing
general performance conclusions.

## Previously recorded million-row snapshot

A second local macOS arm64, CPython 3.13.6 run used the previously recorded
one-million-row CHPYIDX3 snapshot. Its SHA-256 matched the existing
[`2026-12-19-lazy-dictionary-resave-1m` metadata](../../validation/results/2026-12-19-lazy-dictionary-resave-1m/metadata.json),
which describes the first one million RDKit-readable PubChem rows and 999,762
unique SMILES; that provenance and uniqueness were not independently
reconstructed here. The input was one 140,029,362-byte segment, RDKit ECFP4
(profile 6), with queries `CCO`, `c1ccccc1`, `CC(=O)O`, and `CCN`, threshold
0.7, and top-k 10. Over three alternating pairs with an uncleared page cache,
the median total was 4,669.5 ms for four separate searches and 2,547.3 ms for
one batch. The result digests matched across all runs; this compares the two
search paths, not an independent RDKit oracle. Raw timings, input/output hashes
and configuration are in `local-million-results.json`.

The scanner still makes one private temporary copy of the segment per batch.
This measurement uses a local debug build, one host, four queries and a warm
cache; it does not establish cold-start, 10-million-row, peak-RSS or FPSim2
performance. The benchmark accepts `--profile 6` for RDKit-compatible ECFP4
and requires the original snapshot to reproduce these exact bytes.
