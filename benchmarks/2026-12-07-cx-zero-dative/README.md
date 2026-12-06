# CX zero bonds and coordinate bonds on an exposed corpus

This is a development regression screen, not an independent estimate of chemical correctness. For each row of the exposed 10,000-SMILES corpus, RDKit 2026.09.3 chooses one existing single bond deterministically (row index modulo the number of such bonds), changes it to a zero bond, writes noncanonical CXSMILES, and attempts to read that synthetic input. The altered structures are not asserted to be chemically plausible. For readable inputs, the checked normalizer is run and the output is read and canonicalized by the same RDKit build; equality is of its canonical CXSMILES, not independent adjudication.

| Outcome | Rows |
|---|---:|
| RDKit input and output read; canonical CXSMILES equal | 9,809 |
| No single bond available | 32 |
| RDKit could not read its synthetic input | 159 |
| Checked normalizer refused or errored | 0 |
| RDKit could not read output or canonical CXSMILES differed | 0 |

The 159 RDKit input failures are excluded before normalizing. This is an exposed corpus and a single synthetic transformation per eligible row. Atom/bond ordering and aromaticity, unusual valence, and canonicalization are all assessed through one RDKit version. The corpus screen does not establish correctness for all CX extensions, all dative bonds, or other readers.

One readable row, corpus index 8341, also contains a `C:` coordinate-bond field. The #1677 source build rejected it as unsupported; this candidate returned an output whose RDKit canonical CXSMILES matches. Focused Python tests additionally exercise donor direction at either endpoint, multiple `C:` pairs, zero-bond combinations, invalid indices and conflicting declarations.

The tested macOS arm64 CPython 3.13 local source wheel SHA-256 is `9d4b5a2f8a4e9795442ce6d903dd8d241df213f275b871cb22cc68637e3362f2`; it is not a published wheel. The uncompressed `rows.json.gz` SHA-256 is `cf8bb1d020b2b29a087f2b5cb15ba7bdbcb1cb117ec30795425afb4431500c34`; it records input/output pairs, per-row outcomes, versions and native extension hashes. Script SHA-256 is `7f9e7aa6e5a7c18b239583b8839ad7308bf91c478d1b39d1e3b8723e5e1c3057`.

```sh
python scripts/validation/cx_zero_dative_corpus.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/results.json
```
