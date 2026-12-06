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
