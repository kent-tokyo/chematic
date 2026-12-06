# MOL2 formal-charge reader interoperability

The hub's writer previously emitted `charge` entries in UNITY_ATOM_ATTR.
RDKit's MOL2 reader instead uses numeric `AtomExpr` entries; in the absence of
those entries it guesses formal charges. For example, the published chematic
1.3.0 macOS wheel wrote `[CH3-]` such that RDKit 2026.09.3 read `[CH3]`, and
RDKit could not sanitize its `[CH3+]` output. A locally built source wheel
writes both attributes, and RDKit read both back with their original charges.

A numeric AtomExpr suppresses RDKit's charge-guessing path. Thus adding the
attribute alone broke RDKit read-back of `[O-]C=O` and the zwitterion
`[NH3+]CC(=O)[O-]`: their carboxylate `ar` bonds had depended on that path.
The hub writer now retains the explicit single/double orders for carboxylates.
This changes generated MOL2 bond tokens; it does not establish equivalence for
all MOL2 readers. The loss-aware editable record writer synchronizes a numeric
AtomExpr with `charge` when both exist, while preserving AtomExpr-only and
non-numeric opaque source attributes.

Fifteen targeted charged structures, including carbon anions and cations,
formate, a zwitterion, nitrobenzene, ammonium, chloride, borohydride and Fe(II),
matched their input canonical SMILES after read-back by RDKit 2026.09.3,
RDKit 2026.03.3 and Open Babel 3.2.1. The first two read the output directly;
Open Babel's canonical SMILES was reparsed and canonicalized by RDKit 2026.09.3
for comparison. These are targeted compatibility checks, not a broad claim
about charge preservation for arbitrary elements and readers.

A paired comparison on exposed corpus rows 1,000–1,999 used the public 1.3.0
Python wheel as baseline and a local debug source wheel as candidate on macOS
arm64 CPython 3.13.6 with RDKit 2026.09.3. The read-back SMILES were unchanged
on all 1,000 rows; both matched the original input on 745/1,000. A separate
previously recorded published-WASM 400-row export and the local Python source
wheel gave identical RDKit read-back SMILES on all 400, with 307/400 exact for
both. These corpora were used in development and the remaining mismatches
include other stereo/representation issues; neither run proves independent or
general correctness.

`published-1000.json.gz` and `source-1000.json.gz` contain the per-row
comparison inputs and outputs, extension hashes, corpus hash and environment.
The public wheel SHA-256 is
`31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`;
the unpublished debug wheel SHA-256 is
`1be81c29bf72b9538bbac12b0f2b21c64818da496498960582dbc0a181095bf6`.
`wasm-400-summary.json` records the hash of the prior local WASM export and
counts. Reproduce each side of the 1,000-row run in an environment containing
the desired chematic build and RDKit 2026.09.3:

```sh
python scripts/validation/mol2_charge_wheel_differential.py /tmp/mol2-results.json
```

The 15-case regression test is
`crates/chematic-py/tests/test_hub_mol2_formal_charge_rdkit.py`. Rust tests also
check single/double carboxylate bonds and updating paired charge attributes.
The WASM build of this change has not been independently tested.
