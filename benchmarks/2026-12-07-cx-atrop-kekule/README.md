# CXSMILES atropisomer wedges and Kekulization

This is an exposed, synthetic development set, not an independent accuracy benchmark. It exercises RDKit 2026.09.3's treatment of multiple CX wedge directions during sanitization. The generator selects 897 molecules from the pinned 10k corpus with an aromatic–aromatic single bond and assigns three wedge directions, testing all eight signs. The three sets choose wedge locations adjacent to the bond, at arbitrary single/aromatic bonds, or at arbitrary bonds of any order. They overlap and are not independent.

| Wedge locations | Molecules | Cases | Before equal | After equal | Regressions |
| --- | ---: | ---: | ---: | ---: | ---: |
| Adjacent | 897 | 7,176 | 5,564 | 7,176 | 0 |
| Arbitrary single/aromatic | 897 | 7,176 | 7,084 | 7,176 | 0 |
| Arbitrary all bonds | 897 | 7,176 | 6,760 | 7,176 | 0 |

Equality here compares atom-indexed RDKit atropisomer bonds and CW/CCW. Atom number, formal charge and connectivity are also checked. Strict aromatic flags and bond orders agree for 5,400 cases per set; the other 1,776 use different aromatic/Kekule representations and are checked using a nonisomeric canonical-SMILES normalization. That check does not establish equivalence of all stereochemical information. The fixture contains no explicit hydrogen atoms or isotopes. Each result contains every actual axis and records binary hashes; fixtures record RDKit reference axes, seeds, input and generator hashes. The generator and comparator are under `scripts/validation/cx_atrop_kekule_*.py`.

The baseline is source commit `22db8ab89f33cb58c3ecd9767af8fe76b97c5c92` (PR #1678), and both Python 3.13 builds are unoptimized local macOS arm64 builds. Baseline and candidate wheel SHA-256 are `9d4b5a2f8a4e9795442ce6d903dd8d241df213f275b871cb22cc68637e3362f2` and `dfbb4c60b9ae8302d33923eec3b6aba700cbbafcac6f33588c82a99c86deccac`. These are not published release wheels.

`multiaxis-reference.json` and `multiaxis-compare.py` reproduce the exposed 54-molecule set from PR #1644. Before: 72 of 91 reference CIP labels equal, 5 axes unread, 14 labels missing despite detected axes. After: 77 equal and 14 labels missing. Difference files include every unresolved case. The remaining labels require separate CIP work; this change does not solve them.

To reproduce, use RDKit 2026.09.3 and a Python build of the baseline to run:

```sh
python scripts/validation/cx_atrop_kekule_fixtures.py validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/fixtures
python scripts/validation/cx_atrop_kekule_compare.py /tmp/fixtures/adjacent-fixture.json.gz /tmp/adjacent-before.json.gz
python benchmarks/2026-12-07-cx-atrop-kekule/multiaxis-compare.py benchmarks/2026-12-07-cx-atrop-kekule/multiaxis-reference.json /tmp/cip-before.json
```

Repeat the comparisons with the candidate Python build, and repeat the first comparison for `arbitrary` and `all-bonds`. Fixtures include hashes of the specific binary and generator used, so rebuilding a binary changes metadata. The retry models no-coordinate inputs with supported bond orders and no explicit hydrogen atoms; cases outside that scope keep the existing path. These results do not establish performance or correctness for all molecules, coordinate-bearing CXSMILES, or all CIP rules.

Binding checks: `crates/chematic-py/tests/test_cx_atrop_kekule.py` checks the axis and CIP output for both regression cases against fixed RDKit references. `crates/chematic-wasm/tests/cx_atrop_kekule.test.mjs` checks that the same kind of CX input parses and retains wedge metadata in Node WASM; that JSON API does not expose atropisomer assignments, so this is not an independent WASM axis-parity check.
