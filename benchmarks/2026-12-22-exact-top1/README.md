# Low-threshold top-1 exact hits

This local macOS arm64 experiment used the same one-million-row PubChem
SMILES corpus and 20 query SMILES as
[`../2026-12-21-topk-low-threshold`](../2026-12-21-topk-low-threshold/README.md).
Ten queries were sampled from the corpus and ten were outside it. The inside
queries had exact fingerprint hits; none of the outside queries did. The corpus
and query hashes, compiler, binary hashes, IDs, bit-exact scores and raw
timings are recorded in `measurements.json`.

Native single-threaded release builds constructed RDKit ECFP4 indexes from
the same inputs. Each process warmed each precomputed query once, then timed
ten searches at threshold 0.3 and k=1. Three processes per build ran in
alternating paired order with an uncontrolled but warm page cache. The median
of per-process query medians was 1.234 ms before and 0.00423 ms after for
inside queries; for outside queries it was 4.990 ms and 4.951 ms. All IDs and
score bits matched across all samples. These correlated samples show this
specific exact-hit path, not general speedups, Python API timings, top-10
performance, cold-cache performance or independent chemical correctness.

To reproduce, check the recorded corpus hash, then extract the query SMILES:

```sh
python3 -c 'import json; d=json.load(open("validation/benchmark_inputs/search-topk-original-2026-12-21.json")); print("\n".join(q["smiles"] for q in d["queries"]))' > /tmp/top1-queries.smi
cargo build --release -p chematic-fp --example bench_top1_exact
target/release/examples/bench_top1_exact /path/to/db.smi /tmp/top1-queries.smi
```

Build the baseline from the pinned commit and the candidate separately, then
alternate process order. Each output row contains query index, repetition,
result ID, score bits and elapsed nanoseconds; stderr records indexed rows.
The example expects every input molecule to parse and prepare successfully.
