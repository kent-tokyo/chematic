# Reproducing exact fingerprint-search latency

`bench_exact_match_repro.py` measures the Python `PreparedFingerprintIndex` at Tanimoto 1.0. It builds an in-memory index from the first `--limit` nonempty lines of a UTF-8 corpus, taking the first whitespace-delimited token as SMILES. Query positions are sampled reproducibly from successfully indexed rows. `k` is the entire index size, so the test does not intentionally truncate hits. Set `--max-hits` high enough for the workload; this guard checks the size **after** the Python API has returned the result and does not bound that allocation.

Install each wheel in a separate Python environment. Record the installation commands and archive both exact wheel files. This tool records the supplied wheel's hash but cannot prove that it was installed in the corresponding environment. The same corpus bytes, row limit, seed, query count, repetitions, warmups, hit limit, Python build, thread settings and host are required for comparison. Run the arms sequentially in separate processes and alternate their order across blocks. For example:

```sh
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
BASE_PY=/path/to/base/bin/python
CANDIDATE_PY=/path/to/candidate/bin/python
SCRIPT=scripts/benchmarks/bench_exact_match_repro.py
"$BASE_PY" "$SCRIPT" run --corpus corpus.smi --wheel base.whl --output base-0.json --limit 10000 --queries 100
"$CANDIDATE_PY" "$SCRIPT" run --corpus corpus.smi --wheel candidate.whl --output candidate-0.json --limit 10000 --queries 100
"$CANDIDATE_PY" "$SCRIPT" compare --base base-0.json --candidate candidate-0.json --output comparison-0.json
```

The program refuses to overwrite an output and rejects output paths that alias inputs. Each run stores the full corpus SHA-256, source row counts, rejection indices, query positions, per-query timing samples, index-build time, process peak RSS and result digests. It verifies every reported hit has score 1.0, a valid unique source ID, and stable results across repetitions. Comparison checks both ID-set and ordered-ID digests; a mismatch is written to the comparison and produces a nonzero exit status. Digests provide strong evidence of equality, not a substitute for retaining full hit lists when an audit requires them.

The median and nearest-rank p95 pool individual query calls. The paired ratio is the median of per-query median-time ratios; it is not an estimate of a confidence interval. The program does not combine multiple process blocks, flush file caches, enforce CPU affinity, measure disk-backed search, or verify the supplied wheel installation. Record machine conditions separately and examine each block and per-query sample. Small datasets or few samples cannot validate a 10-million-row p95 target.
