# Known exposure graph index

This index covers only the prior sources listed in the draft manifest. It does not read the prospective candidate archive, establish source independence, or attest that the inventory covers all prior experiments and model/parameter provenance. It must not be used to certify a sealed holdout. Each source is checked against its recorded SHA-256 before parsing. Strict `.smi` and JSON `molecules[].smiles` inputs are indexed with the separately pinned RDKit 2026.03.3 screening backend; malformed sources stop the run.

Each output row contains a source and one-based row number, a status, and either graph-key hashes or a refusal reason. Unsupported graphs, incomplete tautomer enumeration and unexpected graph errors are retained as refusals. Empty or unavailable scaffold statuses remain explicit. The hash keys are not anonymous. These limitations, plus incomplete inventory, prevent nonmatches from establishing independence. Future candidate records must be processed with the same backend and graph-module version; identifiers still need a separate audit.

On macOS arm64 with CPython 3.12.13, the 12 source files contain 28,306 rows, of which 27,200 were indexed and 1,106 refused. Of the indexed rows, 24,449 had a scaffold and 2,751 had an empty scaffold. The refusals include 515 incomplete tautomer enumerations, 299 unsupported-element graphs and 273 multicomponent graphs; the [summary](exposure-index-summary.json) records all reasons per source. These are rows, not distinct molecules. The [compressed index](exposure-index.jsonl.gz) and summary were independently checked for hashes, record ordering and count agreement. Refusals must be resolved or conservatively excluded before any complete-overlap claim.

The [supplementary partial keys](exposure-partial-keys.json) retain exact non-isomeric component hashes for 1,098 of the 1,106 refused rows, including all 515 incomplete tautomer enumerations and 273 multicomponent graphs. Eight rows remain unavailable because their SMILES could not be parsed. A key matching a candidate's exact key can flag an exposure for exclusion; a nonmatch **always remains unverified**. These component keys do not recover canonical tautomer, charge-normalized or scaffold coverage, do not make the original refusals fully indexed, and do not establish that the prior inventory is complete. Isotopes and stereochemistry are intentionally ignored in the hash; component matches can conservatively flag salts. The list and original refusal reasons are retained by source row, and its output reproduced byte-for-byte on the same runtime.

Reproduce with the pinned 2026.03.3 wheel and its extracted files and NumPy on `PYTHONPATH`:

```sh
python scripts/validation/blind_exposure_index.py --wheel RDKIT_2026_03_3.whl \
  --index /tmp/blind-exposure.jsonl.gz --summary /tmp/blind-exposure-summary.json
```

The summary records the input file hashes, counts and refusal reasons, program and graph-module hashes, index hashes, backend version and explicit false attestation flags. The gzip index is generated deterministically for the same runtime and inputs. It contains no reference coordinates and is not required to inspect prospective structures.

Verify the saved artifact and its source/hash accounting with `python scripts/validation/verify_blind_exposure_index.py --index INDEX.jsonl.gz --summary SUMMARY.json`.

Reproduce the supplementary keys with `python scripts/validation/blind_partial_exposure.py --wheel RDKIT_2026_03_3.whl --index INDEX.jsonl.gz --summary SUMMARY.json --output /tmp/partial.json`, using the same screening environment. The tool verifies the input index and pinned wheel before processing only the refused prior rows.
