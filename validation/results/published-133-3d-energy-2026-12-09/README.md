# Published v1.3.3 3D: common MMFF energy on reference structures

This is a repeat of the exploratory 210-record reference comparison described
in `../published-133-3d-reference-2026-12-09/README.md`, using the same
published chematic 1.3.3 wheel, RDKit 2025.09.3, two RDKit Book SDF files,
seed, five requested conformers, and 200 optimization iterations. The records
are public and independent holdout status has not been established.

The driver now evaluates each optimized structure from **both** arms with the
same RDKit 2025.09.3 MMFF94 implementation. For each molecule and arm it keeps
the lowest energy among conformers whose own optimizer returned a success
status. The reported energies are kcal/mol; the sign and difference are
meaningful only within the same molecule and force-field setup. Convergence
status is supplied by each optimizer and does not independently prove that an
identical stopping criterion or stationary-point test was used. A molecule is
excluded from a paired comparison if either arm has no successful MMFF94
conformer. UFF fallbacks are not mixed into this comparison.

| Measure | Result |
| --- | ---: |
| Records and successful worker outcomes, each arm | 210 / 210 |
| At least one converged MMFF94 conformer, chematic / RDKit | 199 / 199 |
| Paired molecules with an energy from both arms | 195 |
| Median signed difference, chematic minus RDKit | -5.47 × 10⁻¹⁰ kcal/mol |
| Median absolute paired difference | 3.87 × 10⁻⁸ kcal/mol |
| Difference below -0.01 / within ±0.01 / above +0.01 kcal/mol | 24 / 157 / 14 |
| Minimum / maximum paired difference | -14.354 / +6.828 kcal/mol |

The 0.01 threshold is a post hoc descriptive bin, not a predefined acceptance
criterion. Taking each arm's minimum depends on the sampled conformers and the
number that converged; the two arms had the same count of converged conformers
in 172 of the 195 paired molecules. Energy is a force-field quantity, not an
experimental accuracy measurement, and this result does not evaluate the
native energy returned by chematic or establish general 3D quality. Worker
failures, convergence, structure and timing details are retained per row in
`results.json`; no coordinates are retained there.

Published wheel SHA-256:
`daa004ee585831668d324729d89890edb125b73e8cc26d42aca30f944874c95d`.
The script and source SDF hashes are embedded in `results.json`. The host was
macOS 27.0.1 arm64 with CPython 3.13.6. Reproduce with the pinned data and
packages described in the earlier report:

```sh
python3 scripts/benchmarks/bench_published_3d_unseen.py \
  --rdkit-book-data /path/to/book_data \
  --arm chematic-1.3.3=/path/to/chematic/site-packages \
  --arm rdkit-2025.09.3=/path/to/rdkit/site-packages \
  --set reference --confs 5 --timeout 45 --output /tmp/reference-energy.json
```

The driver process must also import RDKit 2025.09.3. Input order, package
versions, scoring code, and requested conformer count all affect this result.
