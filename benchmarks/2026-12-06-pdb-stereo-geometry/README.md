# Stereo and heavy-atom contact screen for recent PDB ensembles

This is a targeted diagnostic of the 19 scaffold-screened PDB inputs and
conformer arms described in [the previous benchmark](../2026-12-06-3d-new-scaffolds/README.md).
The inputs have been exposed, the historical exposure index is incomplete, and
this is not an independently established holdout. Published chematic 1.3.0 and
RDKit 2026.09.3 wheels were run on macOS arm64 and CPython 3.13.6, using seeds
42 and 43, one worker, 50 requested candidates and MMFF94. Each arm generated
and selected a fresh ensemble; these runs did not have the one-second deadline.
Both libraries succeeded on all 19 inputs for each seed, and all returned
conformers converged under MMFF94.

The RDKit-based strict verifier checks **declared** atom and double-bond stereo
against geometry, distinguishing a contradiction from an unevaluable element.
This dataset contains 19 declared tetrahedral atoms across 14 molecules and no
declared double-bond stereo. The remaining five molecules have no declared
stereo to check. Input atom order, atomic numbers and bond endpoint/type
representations agree between the two libraries on these 19 inputs. An additional
local check found no isotope-labelled atoms, no per-atom formal charge
mismatches and no changes to the heavy-atom prefix when chematic added H.

The separate contact check reports heavy-atom pairs at least four bonds apart
whose distance is below 60% of the sum of RDKit van der Waals radii. This is a
conservative **screening threshold**, not a general steric-validity criterion.
It excludes hydrogen contacts and graph-near pairs and does not assess bond
lengths, angles, energy, ring conformations or stereochemistry not represented
in the input. An ensemble with no flagged contacts is not proven valid.

| Seed | Arm | Returned conformers | With declared stereo | Contradicted | Unevaluable | Close heavy-atom contacts |
|---|---|---:|---:|---:|---:|---:|
| 42 | RDKit post-minimum | 143 | 117 | 0 | 0 | 0 |
| 42 | chematic compact | 143 | 117 | 0 | 0 | 0 |
| 43 | RDKit post-minimum | 146 | 117 | 0 | 0 | 0 |
| 43 | chematic compact | 147 | 118 | 0 | 0 | 0 |

These are conformer counts, not molecule counts; outcomes within a molecule
are correlated. Zero findings here do not establish absence of inversions or
clashes in other molecules. Newly introduced stereo at an unspecified center,
enhanced or axial stereo, explicit-hydrogen geometry and nonbonded H contacts
are outside this diagnostic. RDKit is the geometry-perception oracle for both
arms, so this is not an independent implementation of stereo perception.

Synthetic tests verify a tetrahedral mirror, a flattened indeterminate center,
a double-bond inversion and the heavy-atom pair graph-distance cutoff. The
existing strict verifier tests also cover additional declared stereo cases.
Twelve tests passed locally. Run the recorded screen after decompressing the
selected SDF:

```sh
gzip -dc benchmarks/2026-12-06-3d-new-scaffolds/selected.sdf.gz > /tmp/selected.sdf
python scripts/benchmarks/bench_3d_geometry_screen.py /tmp/selected.sdf \
  --output /tmp/geometry42.json --confs 50 --seed 42 --timeout 120
```

Use `--seed 43` for the second run. `seed42.json.gz` and `seed43.json.gz`
contain the per-molecule and per-conformer results, execution environment and
hashes of the input, scripts, verifier and loaded native extensions. The
uncompressed JSON SHA-256 hashes are respectively
`56e637645f152e65452cf6dae9844f09df79892c262ed758c90a60341aae173a`
and `0b970044bb113f3386fbf92784a136e7b1cf86b075c7ad8d7cb635e3f55f37f6`.
The wheels used have SHA-256
`31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`
(chematic) and
`945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`
(RDKit); their native extension bytes were previously checked against the
loaded modules.
