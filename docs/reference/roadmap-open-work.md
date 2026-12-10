# Open-work ledger

The [CHANGELOG](https://github.com/kent-tokyo/chematic/blob/main/CHANGELOG.md)
tracks completed changes. The [validation report](validation.md) records
each published release and links the dated evidence.

## Release and compatibility

- Compare the next release candidate's Rust, Python and WASM public APIs
  against v1.3.3, including the [Cleanup contract](cleanup-migration.md).
- Qualify the exact release artifacts across Rust, Python and WASM. Preserve
  comparator versions and typed refusals when reporting results.

## Chemistry correctness

- **MCS:** v1.2.1 fixes the v1.2.0 ring/chain input-order regression,
  equal-atom bond-count ties, complete-ring valid-best selection, and typed
  resource limits. Rust MCS queries now retain observed atom and bond
  alternatives under relaxed comparators. Python and WASM now expose these
  alternatives as SMARTS for configurations without charge, isotope, or
  chirality matching. MCS with RDKit FMCS options (threshold, valence, ring
  comparison, seed) has zero mismatches on a pre-registered unseen set of
  2,412 comparisons. Encoding charge, isotope and chirality constraints in the
  result and the explicit-H policy difference remain open. McSplit was
  compared and not adopted (it did not meet the exactness and hard-input
  speed gates). An independent exhaustive test covers all 4,096 pairs
  of four-vertex single-bond carbon graphs, including disconnected inputs and
  a vertex reordering. A fixed sample of 2,048 pairs also exercises C/N
  labels and single/double bonds against exhaustive mappings. Larger graphs,
  other labels, stereo and constrained cases remain outside these tests.
- **Standardization:** adjudicate the remaining Cleanup graph differences
  and the hydrogen-total change in the 575-row metal audit. The
  [Cleanup audit](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-21-cleanup-v122-regression-audit.md)
  records the published wheel and the subsequently tested candidate. A
  [47-row refresh](https://github.com/kent-tokyo/chematic/blob/main/validation/results/cleanup47-rdkit-2025-2026-12-09/README.md)
  records 44 serialized differences and three non-reparsable RDKit outputs on
  a separately identified candidate and comparator version. An in-memory
  follow-up found 15 matching tested graphs after sanitization and 32 rows with
  formula or tested graph differences. Those 32 rows were adjudicated on
  2026-12-09 against RDKit 2026.09.3 with fixed conservation and fixed-point
  criteria: 0 chematic defects, 8 non-conserving RDKit outputs, 16 RDKit
  outputs that change on a second Cleanup and 8 accepted charge-placement
  divergences ([adjudication](https://github.com/kent-tokyo/chematic/blob/main/validation/results/cleanup47-rdkit-2025-2026-12-09/README.md#adjudication-of-the-32-rows-2026-12-09)).
  A further boundary check found that raw RDKit Cleanup SMILES changed formula
  after reparsing in 20 of 44 parseable cases, including all 15 matches after
  sanitization. Those matches do not describe the raw serialized result.
- **CTfile:** one chematic readback failure and ten stereo-only rows remain;
  16 RDKit oracle failures stay outside the chematic failure count.
- **Reaction/SMARTS:** retain the 80 exact reaction rows plus three jointly
  invalid inputs, the 310,000-cell SMARTS gate, autoconf probes,
  BioTransformer-derived cases, and minimized fuzz regressions.
- **R-group:** terminal wildcards and selected labelled/symmetric rows are
  covered. Multi-core alignment, tautomer/core enumeration, and general
  non-terminal R-groups remain outside the contract.
- **File interchange:** expand V3000, MOL2, CML, CIF, SDF, and CDXML semantic
  tests with stratified real files before broad competitor claims.

Closed issues remain represented by regression fixtures; closure does not
broaden the supported domain.

## Trajectories and surfaces (new in 1.3.4)

- XTC, TRR and DCD reads were measured on 105-240 MB files, cold and warm
  cache, against MDAnalysis and mdtraj on one Linux host
  ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/trajectory-scale-2026-12-09/README.md)):
  TRR and DCD were faster, XTC within the range of the two. A second host
  is still to be measured.
- The published WASM package (1.3.4) matched Node exactly in the Safari
  application on macOS ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/safari-published-wasm-2026-12-10/README.md));
  iOS Safari and other physical devices are unverified.
- Formats, surface topology and DelPhi/MRC support have explicit subsets; no
  single test establishes full compatibility. MØD GML interchange stays
  conditional on a real workflow.

## Performance and memory

- Extend the v1.2.2 single-host [descriptor and MCS comparison](benchmark.md)
  to a second host. Measure ASA, QED, reactions and 3D on exact packages where
  comparable. Record parsing, first use, prepared reuse, startup and peak RSS.
- Do not rank rows with unequal outputs, comparator failures, skips, or
  unsupported work. Preparation cost cannot be hidden at another boundary.

## Independent and 3D evaluation

- Frozen holdout v1 was scored once against immutable v1.1.8. SDF graph,
  title, property, and stereo columns are 64/64; MCS atom/bond counts are
  31/64; 3D embed status and stereo graph are 96/96, conformer count 95/96,
  and strict pair-distance coordinates 4/96.
- Those inspected rows are historical evaluation data. Use newly selected
  development rows for MCS and multi-conformer work; do not rewrite the frozen
  score.
- Repeat the checked-ensemble and force-field evaluations on exact published
  v1.2.4 artifacts. Keep the recorded candidate-wheel results and their
  unsupported inputs, stereo outcomes and scorer limitations separate.
- Evaluate typing, energy, gradient, convergence, stereo, clash, conformer
  quality, time, and memory separately on unused data. A
  [published v1.3.3 exploratory reference run](https://github.com/kent-tokyo/chematic/blob/main/validation/results/published-133-3d-reference-2026-12-09/README.md)
  covers 210 public structures, but does not establish an independent holdout
  or measure energy and peak memory. Pre-registered PDB holdouts v3 and v4
  ([v4](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-09-3d-pdb-holdout-v4/README.md))
  show the same ensembles as RDKit 2026.09.3 with the same dielectric on
  900/900 ligand-seed pairs; the distance-dielectric recipe leads at top-5
  but not at top-1, so 3D is reported as RDKit parity.

## Recurring evidence refreshes

- Re-run the official RDKit.js comparison when its pinned package changes.
- Re-run public-package chemistry gates for every release candidate.
- Update competitor-watch claims only from pinned primary sources.

## Dependency classes

- **`local-open`:** implementation, tests, documentation, and source gates in
  this repository.
- **`toolchain-open`:** cross-platform wheels, npm/WASM builds, and browser
  runners that require hosted toolchains.
- **`external-open`:** comparator packages, upstream review, and independent
  adjudication.
- **`data-sealed`:** one-time evaluation data; inspected rows cannot become a
  sealed set again.
- **`historical`:** retained provenance that does not establish current
  behavior.

For the experimental beta-lactam embedding candidates, the original Platinum
split is historical: record 737, originally labelled holdout, was inspected
before a candidate freeze, and the source archive was scanned by graph pattern.
Do not use it as an unused independent source for those candidates. See the
[exposure audit](https://github.com/kent-tokyo/chematic/blob/main/validation/results/platinum-beta-lactam-exposure-audit-2026-12-05.json).

## Accuracy packages

The state of each package (A0 to A6) is kept in one place, the
[roadmap's accuracy package table](https://github.com/kent-tokyo/chematic/blob/main/ROADMAP.md#accuracy-packages).
This ledger lists what remains open and the rule for closing it.

## Completion rule

Every gate records its support domain, versions, corpus, options, failure
policy, and counts for success, failure, refusal, unsupported, and skipped
inputs. A refusal is not a match, source evidence is not package evidence, and
registry availability is not chemistry validation.
