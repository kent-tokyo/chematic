# Standard InChI in WASM: native vs wasm32 (2026-12-10)

The `native-inchi` feature of `chematic-inchi` now builds for
`wasm32-unknown-unknown`: the vendored IUPAC InChI 1.07.5 sources are compiled
with clang against the C library shim in `crates/chematic-inchi/wasm-libc/`,
with allocation, math and `strtod` from `src/native/wasm_libc.rs`.

Check: parse each SMILES with `chematic_smiles::parse`, then
`standard_inchi` and `standard_inchi_key`, once natively (x86-64 Linux) and
once as a wasm32 module in Node.js 22. The script is
`scripts/validation/wasm_standard_inchi/run.sh`.

| Item | Value |
|---|---|
| Molecules | 19,999 (rdkit-js browser 10k, ChEMBL 4,999, NCI first 5k) |
| Standard InChI produced | 19,998 (1 SMILES refused by the parser in both) |
| Lines differing native vs wasm32 | **0** (output SHA-256 identical) |
| Time, native / wasm32 | 4.4 s / 5.5 s |

`crates/chematic-wasm/tests/standard_inchi.test.mjs` repeats the comparison in
CI on every 40th molecule (500) through the published API
(`standard_inchi_from_smiles`, `standard_inchikey_from_smiles`).

Numbers are in `result.json`.
