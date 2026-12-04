# mmCIF query benchmarks

The benchmark compares baseline commit `881cec5b2` with candidate commit `2a24e502d` using CPython 3.12 native extensions built as release wheels. The comparison base `65755ff80` differs from the baseline only in publication documentation and metadata. It calls the exposed extension functions directly with decompressed, already-loaded fixture text. Timed calls include the complete mmCIF parse, query, and creation of Python return objects. Fixture loading and decompression are outside the timed calls.

Each of 20 pairs uses fresh processes, with execution order alternating between baseline and candidate. Every process warms up each operation, then records the median of 10 calls. The reported speedup is the median of the 20 paired ratios. A percentile bootstrap with 10,000 resamples and seed 42 supplies the 95% interval. The raw measurements, input hashes, extension hashes, runtime and platform are in `paired.json`.

Each pair compares the complete serialized outputs for the timed operation and for structure parsing, polymer parsing, chain instances, and deposited connections, including exceptions. Fixture identities and source provenance are documented in the mmCIF fixture READMEs.

Baseline wheel SHA-256 `5cc93feedf0e1870aee174e10b319dda36a60128ab06a0bfd5d23a676ecc7805`. Candidate wheel SHA-256 `7b7d0a459e4be93755b4948f3f89071d1575524941b46a5de7ac8df9f2a5cfc7`.

| Operation and fixture | Baseline ms | Candidate ms | Speedup | 95% interval |
| --- | ---: | ---: | ---: | ---: |
| Residue contacts, 1AKE AP5 A | 8.737 | 3.743 | 2.327 | 2.297–2.367 |
| Residue contacts, 1STP BTN | 2.464 | 1.088 | 2.285 | 2.255–2.362 |
| Chain contacts, 1AAY A/C | 4.293 | 1.817 | 2.372 | 2.349–2.386 |
| Chain contacts, 1BRS A/D | 13.678 | 6.359 | 2.177 | 2.145–2.214 |
| Deposited connections, 4INS | 3.993 | 1.978 | 2.025 | 2.012–2.144 |
| Deposited connections, 1EHZ | 6.961 | 2.757 | 2.537 | 2.512–2.554 |

Both contact queries use a 4 Å cutoff. The 1AKE ligand uses alternate location A. All inputs use model 1 and the deposited coordinates. These numbers apply to the recorded machine, build, and fixtures.
