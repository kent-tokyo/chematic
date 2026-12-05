# CTfile readback audit refresh

The historical [readback audit](../2026-10-18-trust-gates-and-residuals.md) refers to a script subsequently removed. The restored script can reproduce its classification workflow, with a corrected isotope-aware stereo classification and explicit comparisons to the original input. The v2 schema combines atom-property and bond-order differences because comparing atom lists by index does not establish atom identity across reordered graphs.

This development probe uses a wheel built locally from commit `fa8be74a68927802ca808a8368d2b115ebeae939` in the debug profile, CPython 3.13 and RDKit 2025.09.3 on macOS arm64. The wheel SHA-256 is `8ad0548f3ced8485c032b72b739098d399356b6cb7b5b6858d6f5c9f1935fb2e`, and its loaded extension SHA-256 is recorded in `results.json`. The wheel build preceded deletion of its checkout; the audit was run from a fresh checkout whose recorded commit is `91173f51`. The checkout field therefore does not establish wheel provenance. These results are not a released-wheel comparison and cannot be compared directly with the earlier RDKit 2026.09.1 results.

Of 4,072 previously exposed stress rows, 4,039 had exact canonical isomeric readback, 12 differed at input, 14 had oracle readback failure, two had oracle write failure, and five had stereo-only readback differences. The previous chematic readback failure at row 3090 is readable here but has a stereo-only difference against RDKit's own write/read result. Among the 4,044 rows with compatible input and two readable blocks, canonical isomeric SMILES differs from the original on 47 chematic and 52 RDKit readbacks. In all five stereo-only disagreements, chematic matches the input under this metric and RDKit does not. These counts are not chemical adjudication: canonical SMILES cannot represent every CTfile feature or all non-tetrahedral stereo. The 52 changed rows are retained individually. Refusals and oracle failures are retained rather than counted as matches. The report is development evidence, not an independent holdout.

To reproduce, install the desired chematic wheel and pinned RDKit into an isolated environment and run:

```sh
python scripts/validation/rdkit_molblock_readback_parity.py --expected-rdkit 2025.09.3 --output /tmp/readback.json
```

The report records the loaded extension hash and the current checkout commit separately. Independently verify that the extension came from the intended wheel or source revision.
