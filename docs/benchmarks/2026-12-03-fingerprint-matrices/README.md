# Fingerprint matrix benchmarks

Baseline `e677c1d885eb4869c85af5961be01393f09f7525` and candidate `397a14e5a` were built as CPython 3.12 release wheels. The wheel hashes are recorded below. The extension hashes, corpus hashes, Python runtime, platform, per-operation output hashes and every timing are in `paired.json`.

Each corpus supplies its first 512 valid molecules, converted to 2048-bit ECFP4 before timing. Selected co-occurrence bits are the 1024 most frequent bits, with ties resolved by first encounter. Timed operations are GetOnBits and ToBitString on all 512 vectors, a new bit-correlation generator followed by 512 votes and GetCorrMatrix, and sparse Tanimoto similarity on all 512 rows. Result serialization is outside the timed section.

Twenty fresh-process pairs alternate baseline/candidate order. Each operation runs once for warmup and three times for timing, with the within-process median recorded. Speedups are medians of paired ratios. Intervals use 10,000 percentile bootstrap resamples with seed 42. Every pair checks complete serialized outputs for all four operations. Results describe this host, build and fixed datasets.

Baseline wheel SHA-256 `3e0f002cfc226e1ffd48a8cdfe90e171095d46f5313afbc9736b3ece05d73170`. Candidate wheel SHA-256 `2a214c657f94fe7fb03a438386e456c7a16911d70714237532897d2705adb7d6`.

| Corpus | Operation | Baseline ms | Candidate ms | Speedup | 95% interval |
| --- | --- | ---: | ---: | ---: | ---: |
| CHEMBL | GetOnBits | 60.594 | 3.831 | 15.749 | 15.650–15.878 |
| CHEMBL | ToBitString | 80.919 | 2.952 | 27.038 | 26.626–27.424 |
| CHEMBL | Bit co-occurrence | 111.005 | 24.505 | 4.545 | 4.517–4.563 |
| CHEMBL | Sparse Tanimoto matrix | 39.992 | 2.171 | 18.408 | 18.315–18.503 |
| NCI | GetOnBits | 60.954 | 3.233 | 18.936 | 18.831–19.132 |
| NCI | ToBitString | 80.740 | 2.999 | 26.887 | 26.580–27.208 |
| NCI | Bit co-occurrence | 78.943 | 18.439 | 4.310 | 4.268–4.330 |
| NCI | Sparse Tanimoto matrix | 21.755 | 2.086 | 10.449 | 10.408–10.535 |

A separate single-process peak RSS observation, covering fingerprint preparation and all four operations together, was 84.75/85.56 MiB (baseline/candidate) for ChEMBL and 83.73/84.02 MiB for NCI. RSS is a process-wide high-water mark and varies between runs.
