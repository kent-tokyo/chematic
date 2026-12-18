# Prepared fingerprint similarity search

`PreparedFingerprintIndex` computes one fingerprint per accepted SMILES and
reuses it across searches. `search` returns the highest-scoring rows;
`search_threshold` returns rows at or above an inclusive Tanimoto cutoff.
Results are sorted by descending score, then by original input position.

```python
from chematic import PreparedFingerprintIndex

smiles = ["CCO", "CCCO", "c1ccccc1"]
index = PreparedFingerprintIndex.from_smiles(smiles, fp="rdkit_ecfp4")
print(index.search_threshold("CCO", 0.7, k=10))
```

By default (`population_sorted=True`) fingerprints are
grouped by their number of set bits, so searches skip groups that cannot reach
the cutoff. Grouping is done once at construction and uses temporary memory.
`population_sorted=False` keeps the original layout; both modes return the
same IDs, scores and tie order. Measured search and construction times are in
the [2026-12-08 record](https://github.com/kent-tokyo/chematic/tree/main/benchmarks/2026-12-08-similarity-near-threshold).
Actual speed and memory use depend on the data, cutoff, query and machine.
For sorted indexes with at least 4,096 eligible entries, low-cutoff searches
requesting at most 16 hits can tighten their candidate bound using the current
worst retained score. Ties remain eligible and are ordered by original ID;
this optimization does not change the requested threshold or result contract.

Invalid inputs and fingerprint preparation failures are skipped. Use
`index.failed_indices()` to inspect their **original input positions**. Search
results also refer to original input positions. `get_smiles(i)`, in contrast,
uses the compact accepted-record index: if rows were skipped, it is not
necessarily indexed by a search result's original position. The Python index
is fixed after construction.

The `rdkit_ecfp4` profile is the RDKit-compatible radius-2, 2,048-bit Morgan
fingerprint; other supported fingerprint types are described in the Python
API. A finite threshold from 0.0 through 1.0 is required. A zero cutoff
includes zero-similarity hits, and `k=0` returns an empty list. A score of 1.0
means the selected fingerprints match; fingerprint collisions mean it does
not by itself establish that two molecular structures are identical.

For several independent searches, `search_threshold_batch` accepts a SMILES,
threshold and maximum result count for each query. The returned lists follow
query order and use original input positions, including when invalid database
rows were skipped.

```python
results = index.search_threshold_batch([
    ("CCO", 0.7, 10),
    ("c1ccccc1", 0.9, 5),
])
```

The batch validates query counts, each threshold and the requested total
number of result slots before searching. An invalid SMILES rejects the whole
batch. Work runs without the Python GIL. Each query uses the existing index
search path independently, so batching does not imply a single index scan or a
measured speedup. `threads=2` runs the queries in a private two-thread pool;
the default is serial. The limits bound requested output slots, not temporary
memory inside the underlying search. Optional keyword limits let callers reduce
the default bounds.
