# Open-work ledger

The [CHANGELOG](https://github.com/kent-tokyo/chematic/blob/main/CHANGELOG.md)
tracks completed changes. The [validation report](validation.md) records
each published release and links the dated evidence.

## Release and compatibility

- Compare the next release candidate's Rust, Python and WASM public APIs
  against v1.3.8, including the [Cleanup contract](cleanup-migration.md) and
  the non-standard marker of the pure-Rust InChI
  ([InChI migration](inchi-migration.md)).
- Recheck Standard InChI and InChIKey on the public wheel, npm package and
  crates.io CLI for each published release. For v1.3.5 all three generated
  identical strings on 19,998 inputs and shared one refusal
  ([published artifact report](https://github.com/kent-tokyo/chematic/blob/main/validation/results/published-135-standard-inchi-2026-12-12/README.md)).
- RDKit 2027.03 preview profile (opt-in, in review): keep the default on
  RDKit 2026.09 and re-run the development-branch oracle when RDKit's branch
  moves. Switch the default only after RDKit 2027.03 is released and the
  published-wheel gates pass against it.
- Qualify the exact release artifacts across Rust, Python and WASM. Preserve
  comparator versions and typed refusals when reporting results.

## Chemistry correctness

- **MCS:** MCS with RDKit FMCS options (threshold, valence, ring comparison,
  seed) has zero mismatches on a pre-registered unseen set of 2,412
  comparisons. The SMARTS result encodes charge, isotope and representable
  tetrahedral constraints. Python's concrete MCS preserves matched
  charges, isotope labels and full absolute tetrahedral centers with
  distinguishable ligands. The explicit-hydrogen difference is a kept
  policy, not an open defect: the native `AnyHeavyAtom` comparator excludes
  H, and the RDKit-compatible comparator (`rdkit_any_heavy_atom`) matches
  explicit H to H, giving RDKit 2026.09.3's atom counts on four explicit-H
  probes checked on 2026-12-16. Exhaustive small-graph tests and the Lean
  reference cover inputs up to six atoms; larger graphs, stereo and
  constrained cases are tested against witnesses only.
- **Standardization:** adjudicate the remaining Cleanup graph differences
  and the hydrogen-total change in the 575-row metal audit. On its potassium/
  phenol residual, the published 1.3.5 wheel and RDKit 2026.09.3 both lose
  one hydrogen; three constructed controls are recorded alongside it
  ([diagnostic](https://github.com/kent-tokyo/chematic/blob/main/validation/results/cleanup-potassium-published-135/README.md)).
  The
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
- **CTfile:** the later 4,072-row development audit read the previously
  failing row successfully and found five stereo-only differences against
  RDKit's own readback. In all five, chematic matched the input under RDKit
  canonical isomeric SMILES. Oracle failures and input differences are
  counted separately. This does not adjudicate CTfile features outside that
  metric. A subsequent candidate reduced the number of chematic readbacks
  differing from input from 47 to 44 on 4,044 comparable rows, using local
  debug wheels and RDKit 2025.09.3
  ([refresh](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-ctfile-readback-refresh/README.md),
  [follow-up](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-dative-unspecified-stereo/README.md)).
  On the published 1.3.7 wheel against RDKit 2026.09.3, all 44 chematic
  readbacks that differ from the input also differ in RDKit's own write/read
  (36 non-tetrahedral centres a MOL block cannot hold, six dative-bonded
  centres RDKit's reader drops, two E/Z cases), and chematic matches the input
  in all 18 stereo-only disagreements
  ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/ctfile-readback-published-137-2026-12-16/README.md)).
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

## Trajectories and surfaces

- Trajectory files of any size are read through streaming and indexed
  readers (Rust, Python, WASM). On 20 MDAnalysisTests real files, 18 read
  like MDAnalysis and mdtraj by default; the other two DCDs are refused until
  their cell convention is named
  ([record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-10-trajectory-real-files/README.md)).
  Those files are now development data.
- XTC, TRR and DCD reads were measured on 105-240 MB files, cold and warm
  cache, against MDAnalysis and mdtraj on one Linux host
  ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/trajectory-scale-2026-12-09/README.md)).
  XTC decoding has since become about 2.4x faster; a second host is still to
  be measured.
- The published WASM package (1.3.4) matched Node exactly in the Safari
  application on macOS ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/safari-published-wasm-2026-12-10/README.md));
  iOS Safari and other physical devices are unverified.
- Formats, surface topology and DelPhi/MRC support have explicit subsets; no
  single test establishes full compatibility. MØD GML interchange stays
  conditional on a real workflow.

## Structural biology

The phases and their closing rules are in the
[roadmap](https://github.com/kent-tokyo/chematic/blob/main/ROADMAP.md#structural-biology-plan).

- Phases 1–3 are released in 1.3.5. The selection, environment and export
  references record 1STP assembly separation, 1AKE contacts, independent
  distance checks and independent parser readback
  ([environment](https://github.com/kent-tokyo/chematic/blob/main/docs/reference/mmcif-environment.md),
  [export](https://github.com/kent-tokyo/chematic/blob/main/docs/reference/mmcif-export.md),
  [ligand export](https://github.com/kent-tokyo/chematic/blob/main/docs/reference/mmcif-ligand-sdf-json.md)).
- Solvent-accessible surface area (chosen 2026-12-16): per-atom areas equal
  FreeSASA 2.2.1 on the nine repository files; the pre-registered PDB set is
  run by `mmcif-sasa-freesasa.yml`
  ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/mmcif-sasa-freesasa-2026-12-16/README.md)).
  Not covered: Lee-Richards, relative SASA, radii for metals.
- Candidates after Phase 3 are scoped one at a time (need, maintenance cost,
  fit) before any work starts: crystal symmetry, modified residues, glycans,
  NMR multi-model statistics, φ/ψ, BinaryCIF, predicted-structure
  confidence.

## Performance and memory

- Repeat the [published 1.3.5 comparison](speed-comparison.md#one-million-molecules)
  on Linux x86-64 and Windows. The current SMARTS, Morgan and TPSA measurements
  cover a single Apple M4. The 21 alternating pairs use a 1,000-row sample.
- The [Linux toolkit comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-09-toolkit-landscape/README.md)
  includes separate canonical SMILES and similarity reruns with source builds.
  Repeat the similarity comparison with published wheels on the same host as
  FPSim2 and chemfp. The 1.3.5 wheel pilot timed chematic alone for this task.
- Long tail of canonical SMILES generation: the Linux 1.3.5 wheel took
  10.96 seconds on `CHEMBL558359`. On 2026-12-16 the published 1.3.7 wheel
  wrote it in 5 ms and timed every ChEMBL 36 row (2,854,815, no parse
  failures, one GitHub-hosted Linux runner): mean 25 µs, p99.9 0.51 ms,
  maximum 0.88 s (`CHEMBL2179464`, 780 atoms). Small molecules near 90 ms
  (`CHEMBL478873`, 28 atoms) remain to be looked at.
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
- Evaluate typing, energy, gradient, convergence, stereo, clash, conformer
  quality, time, and memory separately on unused data. A
  [published v1.3.3 exploratory reference run](https://github.com/kent-tokyo/chematic/blob/main/validation/results/published-133-3d-reference-2026-12-09/README.md)
  covers 210 public structures, but does not establish an independent holdout
  or measure energy and peak memory. Pre-registered PDB holdouts v3 to v5
  ([v5](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-09-3d-pdb-holdout-v5/README.md))
  show RDKit parity with the same distance dielectric. The opt-in basin first
  pick, which now only reorders the energy-first set, passed holdout
  [v6](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-10-3d-pdb-holdout-v6/README.md)
  (PDB 2021H1): top-1 290 vs 282, top-5/top-10 equal (479/520). The gain is
  about 1 % and one seed of three is behind, so 3D is still reported as RDKit
  parity.
- 2D depiction: narrow forks (38 of 5,997 PubChem rows vs RDKit 2 and
  Indigo 4) are the remaining measure where chematic trails
  ([holdout](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-09-depiction-holdout/RESULTS.md)).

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
