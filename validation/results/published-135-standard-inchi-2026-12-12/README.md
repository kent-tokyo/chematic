# Published Standard InChI in 1.3.5 (2026-12-12)

We compared the PyPI wheel, full npm web package loaded in Node, and a CLI
built by `cargo install --locked` from crates.io. The comparison used macOS
27.0.1 arm64, CPython 3.12.13, Node.js 24.5.0 and rustc 1.100.0.

| Artifact | SHA-256 |
| --- | --- |
| PyPI `chematic-1.3.5-cp312-cp312-macosx_11_0_arm64.whl` | `04609f8495e54e69b0acdc4d8177a518b80b7aaef302aeeb1ab1e1609c70ef5d` |
| npm `@kent-tokyo/chematic@1.3.5` tarball | `03ca8ff7652dfb0e8cf4909a674d388c1af59cae67f0525f484986d4466c4f3f` |
| crates.io `chematic-cli-1.3.5.crate` | `78f0703f04133c22c057dd7fb77cfddb84fffb6a2eab74912f1e4bc088d91f9d` |
| Locally installed `chematic` CLI executable | `ba6d3e83f74a33b8709fcd44c59a5a21ac859fcb03a4095e1279df1ccd91ea60` |

The wheel and crate hashes matched the registry metadata. The npm tarball
matched the registry's SHA-512 integrity value.

The three corpora come from commit `f255bf3dee06b2824cbca585dd14f65f5e919e8a`.

| Corpus path | Nonempty rows | SHA-256 |
| --- | ---: | --- |
| `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` | 10,000 | `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f` |
| `scripts/fixtures/chembl_accuracy_corpus_4999.smi` | 5,000 | `1c47371dcbe37f4e0a141bf545b72bf238de2761fa3894fa251a552d84728d3e` |
| `scripts/fixtures/nci_first_5k_smiles_only.smi` | 4,999 | `1d9fa413f33c4d2e2f2da9742cdbd7ce8f39d33b0b9fd78ce012a0b7f24e031d` |

- **19,998** rows produced identical Standard InChI and InChIKey strings
  across the three packages. This includes the Python and WASM
  conversion-hub InChI outputs.
- **1** row was rejected by all three packages. The Python parser identified
  excessive explicit oxygen valence on line 4509 of the NCI fixture.
- **0** rows differed. The npm output also matched all 500 pairs in the
  existing native reference fixture.
- In the informational RDKit 2026.09.3 comparison, 19,989 InChI strings
  matched and RDKit refused 10 inputs.

[The JSON report](result.json) contains the counts and the SHA-256 of the
Python InChI and InChIKey output stream. The result covers these inputs and
package variants. Browser execution and other wheel platforms remain
unverified in this comparison.

The [published-artifacts workflow](../../../.github/workflows/published-artifact-recheck.yml)
installs the pinned artifacts, initializes the npm web module under Node,
runs [the parity script](../../../scripts/validation/distributed_standard_inchi_parity.py)
and retains the versions, hashes and parity report.
