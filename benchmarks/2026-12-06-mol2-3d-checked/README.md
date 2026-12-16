# Checked 3D MOL2 on exposed lost-stereo examples

The input set comprises the 73 molecules in PR #1654's 400-row published-WASM
triage where an atom stereo tag was lost on 2D MOL2 read-back. The local
source-build Python API `smiles_to_mol2_3d_checked` was run with seed 42 and at
most two embedding attempts. It performs a heuristic geometry/stereo screen and
compares an in-process RDKit-compatible MOL2 read-back with its input canonical
SMILES. Accepted MOL2 text was then read by independent RDKit 2026.09.3.

| Outcome | Molecules |
|---|---:|
| Returned MOL2, RDKit canonical isomeric SMILES equals input | 40 |
| Rejected because in-process read-back identity differs | 29 |
| Rejected because in-process MOL2 reader returned an error | 3 |
| Rejected during embedding or input validation | 1 |
| Returned MOL2 with different RDKit isomeric SMILES | 0 |

The complete per-row outcomes are in `rows.json`. This is an exposed,
selected set and a local macOS arm64 CPython 3.13 debug wheel, not a public
release, independent holdout or general false-acceptance measurement. The
in-process reader is an RDKit port and can differ from actual RDKit. Success
on these 40 examples does not guarantee that another reader, molecule or
stereo class will produce the same identity. Explicitly unspecified centers
can acquire 3D stereo and are rejected when detected by the in-process check.
Generated conformers are not experimental structures.

Reproduce with a source build and RDKit 2026.09.3 installed, plus the triage
`report.json` from #1654:

```sh
python scripts/validation/mol2_3d_checked_coverage.py /path/to/report.json \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/results.json
```

The corpus SHA-256 is
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
The tested local wheel SHA-256 is
`9a78cacacb3b240151759210c7e3cc6ffef42569f84f1f0f057040b2e5f26202`.

## Full exposed 400-row check

The same source-build wheel and seed were run on every row of the exposed
400-molecule set, with each row isolated in a subprocess and a 60-second wall
timeout. The API returned 246 MOL2 records, and independent RDKit read all 246
with identical canonical isomeric SMILES. Of 154 rejected inputs, 129 had an
in-process identity mismatch, 24 failed in-process MOL2 read-back and one
failed embedding or input validation. There were no timeouts or worker errors.
`full400.json` contains each result and rejection message. This does not show
that all 246 preserve stereochemistry in every MOL2 reader or on unseen input.

The 24 read-back errors in this experiment report tetravalent neutral nitrogen
in the in-process port. They merit further investigation against the pinned
RDKit version. The results do not establish their underlying cause.

Reproduce from the same local source build:

The current harness emits `mol2-3d-differential/2` and checks the RDKit input
before attempting conversion. It distinguishes input and output reader
failures, so its categories should not be combined directly with the historical
`full400.json` counts above. It will not replace an existing output unless
`--overwrite` is supplied explicitly. The default corpus remains pinned by
SHA-256; a different corpus requires its hash via `--corpus-sha256`.

```sh
RAYON_NUM_THREADS=1 python scripts/validation/mol2_3d_full_differential.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/full400.json
```
