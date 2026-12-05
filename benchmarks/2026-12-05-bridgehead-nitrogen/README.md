# Bridgehead nitrogen: CIP, serialization and 3D diagnostics

The follow-up ETKDG sample in the [combined rounding report](../2026-12-05-etkdg-combined-disjoint/README.md) contained one specified label that neither RDKit nor chematic's 3D diagnostics could evaluate. Its input is `Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21`. Atom 9 is a neutral three-coordinate nitrogen with a declared tetrahedral tag and three carbon neighbours. This is one molecule, not a general estimate of nitrogen support.

On the published macOS arm64 chematic 1.2.13 and RDKit 2026.09.3 CPython 3.12 wheels:

- RDKit's `rdCIPLabeler` assigns `S` to atom 9 for the input; chematic's default accurate `cip_stereo()` assigns `R`.
- RDKit-generated atom-mapped randomized SMILES give 64 distinct spellings of the same molecule, with RDKit assigning the mapped nitrogen `S` in all 64. Chematic assigns `S` for 31 and `R` for 33. These are 64 spellings of one structure, not 64 independent structures.
- For the same input, chematic `random_smiles(seed)` followed by RDKit parsing yields nitrogen `S` for seeds 1, 2, 4, 5, 6 and 7, and `R` for seed 3. Thus this output is not a safe RDKit stereo-preserving rewrite for this example. No conclusion is made for other compounds or seeds.
- RDKit's 3D inference from its own seed-42 ETKDGv3 coordinates removes the N tag, so it does not supply a 3D CIP oracle for this center. Chematic's `stereo_3d_diagnostics()` likewise reports atom 9 as `Unevaluable(UnsupportedCoordination)` on those coordinates; the other two declared centers are satisfied. This does not prove the N coordinates are correct or inverted.

[Published-wheel observations](published-wheel.json) include each spelling, labels, seeds, source versions and extension hash. `probe.py` produces byte-identical output on repeat runs on this host. The RDKit wheel SHA-256 is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`; chematic's wheel SHA-256 is `4dbde8f3b9e2f55548ca6e6fa081022b0ecc97b698ec61ec75593d2d9d570ab6`. Run with both wheels and NumPy installed:

```sh
python benchmarks/2026-12-05-bridgehead-nitrogen/probe.py result.json
```

## Implementation finding and next gate

The repository already records the raw-graph versus RDKit-reader discrepancy for this exact input in `cip_mode_accurate_reports_lone_pair_centres`. The RDKit-compatible reader's degree-three parity adjustment accounts for certain ring-closure spellings; the ordinary accurate CIP graph follows its own stored ordering. Separately, `random_smiles` remaps stereo orders during atom permutation but does not account for that reader-specific lone-pair convention when the output traversal changes. An experimental correction applied the reader's single-ring-closure rule to this N and added a pyramidal geometry check. It made the 64 RDKit-generated spellings agree and correctly distinguished a reflected and near-planar geometry in a fixed-coordinate test, but **failed** `accurate_labels_and_abstentions_survive_atom_reordering` for chematic's own generated seed-3 spelling. It was discarded; no implementation change is proposed here.

A safe fix must make parsed representation, accurate CIP, the normal and canonical/random SMILES writers, graph permutation, 3D verification and repair agree on the same parity convention. It must distinguish actual lone pairs from implicit or explicit H, handle input spellings with zero, one and multiple ring closures, preserve normal non-N stereo and fail closed for planar or otherwise unsupported geometry. Validate both `@` and `@@`, randomized traversals and atom renumbering against independent readers and known fixed coordinates before enabling a change. Re-test downstream CIP migrations and 3D/repair APIs; do not infer correctness merely from this one structure or from RDKit's inability to infer this N from 3D.
