# OpenBind EV-A71: preregistered exploratory 3D comparison

The selection and scoring protocol was committed as
[`e7b206e16b02ff49215a23b93dd52f57534862bb`](https://github.com/kent-tokyo/chematic/commit/e7b206e16b02ff49215a23b93dd52f57534862bb)
before the two selected files were retrieved. The tested implementation was
the published chematic 1.3.3 CPython 3.13 macOS arm64 wheel, with RDKit
2025.09.3 as both comparator and common scorer. The wheel hash and all 50
installed wheel files other than pip-rewritten `RECORD` were checked against
the wheel. Each arm ran in its own process with one thread and a 45-second
limit. The protocol requested five ETKDGv3 conformers, seed 42, and 200
iterations of MMFF94; UFF fallback and failures were retained explicitly.

The source is the [Rowan OpenBind EV-A71 benchmark](https://github.com/rowansci/openbind_ev_a71_rbfe/tree/b0a786cc2a46c5753de4e0bca92066b54802ef07)
at commit `b0a786cc2a46c5753de4e0bca92066b54802ef07`. The two SDFs and the
repository's MIT license are preserved under
`validation/benchmark_corpora/openbind-2026-12-09/`. Their Git blob IDs and
SHA-256 hashes were checked on retrieval; the upstream README identifies the
original crystallographic data as CC0.

## Selection and exposure screen

| Observation | Count |
| --- | ---: |
| Records in source files named for 76 and 32 poses | 108 |
| Parse failures in those source files | 0 |
| Duplicate canonical isomeric keys | 32 |
| Unique molecules selected by the preregistered first-occurrence rule | 76 |
| Unique molecules matching a successfully parsed tracked reference graph | 0 |

Although the upstream paths name two series, the 32-record file has the same
32 canonical isomeric keys, in the same order, as the start of the 76-record
file. It must not be counted as a second independent series. The source's
representative crystal structures and this duplicate observation are retained
without alteration. This limited collection is not a representative sample of
general drug-like molecules.

`exposure.json` records SHA-256, record and parse-failure counts for 77 tracked
SDF/SMI files from baseline commit `e98b6f1e` and two RDKit Book SDF files.
Twenty records in six screened files could not be parsed, so they were not
available for matching. The screen does not cover other file types, untracked
or private inputs, external development/training, stereoisomers or tautomers
with different keys. Consequently, zero recorded exact matches is **not proof
of global non-exposure**, and this should not be called an independently
established unused holdout. The exposure-screened subset and the full set of
76 unique molecules happen to be the same in this observation.

## Results

| Measure | chematic 1.3.3 | RDKit 2025.09.3 |
| --- | ---: | ---: |
| Successful worker outcomes | 76 / 76 | 76 / 76 |
| Conformers generated | 380 / 380 | 380 / 380 |
| MMFF94 optimizations not converged in 200 iterations | 376 / 380 | 377 / 380 |
| Median best heavy-atom RMSD to crystal, Å | 1.469 | 1.415 |
| Best RMSD ≤ 1 Å / ≤ 2 Å | 16 / 73 | 16 / 75 |
| Conformers with detected stereo violations | 0 | 0 |
| Molecules with at least one converged MMFF94 conformer | 3 | 3 |

All RMSD summaries include nonconverged conformers, so they describe sampled
geometry, not converged minima. The paired median best-RMSD difference
(chematic minus RDKit) was +0.00775 Å across 76 molecules, with a range from
−1.515 to +1.521 Å. No worker timed out. Stereo checking covers the declared
stereochemistry represented by the shared scorer, not every stereochemical
case. Best-of-five RMSD measures whether a pose was sampled; it does not show
that an algorithm could select that pose without its reference.

Only **two** molecules had a converged conformer from both arms, so a general
energy comparison is unsupported. Their common-scorer minimum-energy
(chematic minus RDKit) differences were approximately +0.00000010 and −3.7383
kcal/mol. Each implementation supplied its own convergence flag, and the
number of converged conformers can differ. These are force-field energies, not
experimental energy measurements. `results.json` retains every selected row,
outcome, score, convergence count, timing and input identity; it does not retain
generated coordinates. This small related set and the limited exposure screen
cannot support a population-level accuracy or speed ranking.

## Reproduction

The run used macOS 27.0.1 arm64, Python 3.13.6, RDKit 2025.09.3, and the
published chematic 1.3.3 wheel. Source inputs are pinned by the frozen protocol;
the two RDKit Book files are identified in `exposure.json`. The screen script
SHA-256 was `381a77ce3e3ead072e54cba7a07905e9ce68d446e3e375167bab7b6a93fa17d9`;
the driver and scorer hashes, settings and installed-wheel check are recorded
in `results.json`.

```sh
python3 scripts/validation/screen_openbind_exposure.py \
  --book-dir /path/to/rdkit-book-data --output /tmp/openbind-exposure.json
cmp /tmp/openbind-exposure.json validation/results/openbind-3d-2026-12-09/exposure.json
python3 scripts/benchmarks/bench_openbind_frozen.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site-packages \
  --rdkit-site /path/to/rdkit/site-packages --output /tmp/openbind-results.json
```

The driver itself must also import RDKit 2025.09.3. Exact coordinates,
software builds, scorer semantics and input order all affect results.

## Post-hoc 1,000-iteration diagnostic

After seeing the 200-iteration results, the first three source-ordered
molecules were tried at 1,000 iterations; both arms then reported all 15
conformers converged. This observation motivated a **post-hoc**, not
preregistered, rerun of all 76 unique molecules at 1,000 iterations. It uses
the same wheel, RDKit scorer, input hashes, seed and requested five conformers;
constrained embedding was omitted because the diagnostic concerns unconstrained
optimization. The 200-iteration results above remain unchanged.

| Measure | chematic 1.3.3 | RDKit 2025.09.3 |
| --- | ---: | ---: |
| Successful worker outcomes | 76 / 76 | 76 / 76 |
| MMFF94 optimizations reported converged | 380 / 380 | 380 / 380 |
| Median best heavy-atom RMSD to crystal, Å | 1.475 | 1.522 |
| Best RMSD ≤ 1 Å / ≤ 2 Å | 17 / 70 | 14 / 72 |
| Molecules with at least one converged MMFF94 conformer | 76 | 76 |

For the 76 paired molecules, the median best-RMSD difference (chematic minus
RDKit) was +0.0000145 Å; individual differences ranged from −1.462 to +1.576 Å.
The median difference of the lowest common-scorer MMFF94 energies was
+0.00000012 kcal/mol, ranging from −4.737 to +6.872 kcal/mol. Each arm reports
its own convergence status, and the lowest energy depends on the structures
sampled. The higher limit resolved the observed status flags in this fixed
run; it does not imply that 1,000 iterations suffices for arbitrary molecules,
or does convergence prove a physically correct pose. The set remains a single
related series with the exposure and representativeness limits above.

The results and source hashes are in `posthoc-1000.json`. The driver verifies
the baseline result's exposure-report hash, both source SDF hashes, the exact
wheel hash and installed wheel files before running:

```sh
python3 scripts/benchmarks/bench_openbind_iterations.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site-packages \
  --rdkit-site /path/to/rdkit/site-packages --output /tmp/openbind-1000.json
```

## Post-hoc structured-file exposure screen

After scoring, a supplementary screen examined all 316 tracked CSV, TSV and
JSONL files (including gzip variants) in the same baseline commit. It searched
only string values in columns or JSON object fields named `smi` or ending in
`smiles`, case-insensitively. It found 471,512 such values across 195 files;
1,723 values failed RDKit parsing, and no candidate key matched a parsed value.
No file-level parse errors were recorded. The other 121 files yielded no
strings under the selected field names. File hashes and counts are in
`posthoc-structured-screen.json`.

This is a post-hoc diagnostic and did not change the preregistered selection,
exclusions or scores. Unnamed columns, differently named fields, whole JSON
files, other formats, invalid values and private or external data remain
outside the screen. These additional zero matches therefore still do not prove
that the molecules were unused in development. Reproduce the supplementary
check with RDKit 2025.09.3 and compare its output to the committed record:

```sh
python3 scripts/validation/screen_openbind_structured.py \
  --output /tmp/openbind-structured-screen.json
cmp /tmp/openbind-structured-screen.json \
  validation/results/openbind-3d-2026-12-09/posthoc-structured-screen.json
```

## Post-hoc process memory

A separate post-hoc run measured one fresh child process per molecule and arm,
using the same 76 SMILES, five conformers, seed and 1,000-iteration limit. The
process performs Python imports, embedding, MMFF94, a separate UFF optimization
and pruning; it omits constrained embedding and the common RDKit scoring in
the parent. The macOS `wait4` maximum RSS includes the Python runtime and
loaded libraries, not just the chemical algorithm. It excludes the filesystem
cache. Arms ran sequentially, with order alternating by molecule. There was
one observation per molecule and arm, so this is not a repeatability study.

| Peak child RSS | chematic 1.3.3 | RDKit 2025.09.3 |
| --- | ---: | ---: |
| Median bytes | 50,282,496 | 73,555,968 |
| Maximum bytes | 51,167,232 | 74,678,272 |

All 152 child processes completed, produced five conformers and reported all
MMFF optimizations converged; no worker timed out. The median per-molecule
RSS difference (chematic minus RDKit) was −23,240,704 bytes. The two Python
packages and their initialization paths are different, and the data are a
single related series on one macOS arm64 host. These values do not establish
algorithm-only memory use or a general performance ranking. The child wall
times in `posthoc-rss.json` include startup and polling and should not be
interpreted as a controlled algorithm speed comparison.

The tool verifies the published wheel and its installed files, the fixed
baseline hash and record count, and records the scorer and driver hashes.
`posthoc-rss.json` records the output, RSS, version and timing for every child:

```sh
python3 scripts/benchmarks/measure_openbind_rss.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site-packages \
  --rdkit-site /path/to/rdkit/site-packages --output /tmp/openbind-rss.json
```

## Post-hoc common-force-field gradients

We reran the same 76 molecules, five conformers per arm and 1,000-iteration
limit. The rerun reproduces every per-molecule minimum converged common-MMFF
energy from `posthoc-1000.json` within 1e-7 kcal/mol. On each final coordinate
set, the *same* RDKit 2025.09.3 MMFF94 implementation evaluates the Cartesian
energy gradient. All 380 structures per arm reported convergence in their own
optimizer. L2 norms over all Cartesian components, in kcal mol⁻¹ Å⁻¹:

| Gradient norm | chematic 1.3.3 | RDKit 2025.09.3 |
| --- | ---: | ---: |
| Median | 0.006167 | 0.000753 |
| 90th percentile | 0.009855 | 0.001160 |
| Maximum | 0.024275 | 0.001790 |
| Norm > 0.01 (post-hoc descriptive threshold) | 36 / 380 | 0 / 380 |

Percentiles use the nearest observed value. The two arms use different
optimizers and stopping rules, and the threshold was chosen after inspecting
the results; it is a descriptive marker, not a pass/fail standard. These are
five correlated conformers for each of 76 related molecules, not 380 independent
molecules. A smaller common-potential gradient means closer to a stationary
point under this particular scorer and coordinate ordering; it does not prove
that the conformation is physically correct, a local minimum, or close to an
experimental pose. The input remains an exposed, narrow set with independent
holdout status unproven. The comparison does not establish a general ranking.

The scorer checks finite coordinates, matching atom counts and finite gradient
components; an ethanol fixture checks the gradient norm against independent
central finite differences of the common MMFF energy. Results, all 760
per-conformer norms and statuses, source and script hashes, and wheel provenance
are in `posthoc-gradients.json`. Reproduce with RDKit 2025.09.3:

```sh
python3 scripts/benchmarks/measure_openbind_gradients.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site-packages \
  --rdkit-site /path/to/rdkit/site-packages --output /tmp/openbind-gradients.json
```

### Same-start stopping-rule probe

To investigate the gradient difference, a separate post-hoc probe took the
first ten rows, generated one initial conformer with RDKit ETKDGv3 (seed 42),
and fed those exact coordinates to both 1,000-iteration MMFF optimizers. Both
reported convergence in all ten cases. At the chematic final coordinates, the
common scorer's energy was negative in all ten; the energy difference from
the separately optimized RDKit final coordinates was at most 7.09e-7 kcal/mol.
The common gradient norms were higher for chematic in all ten. These cases
show that different initial geometries alone do not explain the observed gap.

The source code offers a version-specific explanation. The
[RDKit 2025.09.3 convergence test](https://github.com/rdkit/rdkit/blob/fd677c59b21ffbf50157752102216660324ac1f1/Code/Numerics/Optimizer/BFGSOpt.h#L251-L264)
uses `max(energy × scale, 1)` in its denominator. The
[RDKit 2026.09.3 test](https://github.com/rdkit/rdkit/blob/2b54009e0b381fa12447402412dd0701d16f8138/Code/Numerics/Optimizer/BFGSOpt.h#L296-L309)
and the [chematic 1.3.3 source](https://github.com/kent-tokyo/chematic/blob/v1.3.3/crates/chematic-ff/src/rdkit_bfgs.rs#L166-L181)
use `max(abs(energy) × scale, 1)`. For these negative-energy cases, the latter
denominator is larger. Applying both formulas to the common scorer's final
coordinates and gradients, all ten chematic outputs meet the 2026-style 1e-4
criterion and all ten exceed the 2025-style criterion; all ten RDKit outputs
meet the latter. This is consistent with the stopping-rule difference explaining
these examples. The probe computes tests after optimization with a common
scorer, rather than instrumenting either optimizer's internal termination, so
it does not prove the actual exit reason in each run. Small-step termination
and differences between force-field implementations remain possible.

The probe verifies the same published wheel and records every value in
`posthoc-stopping-probe.json`. Its selected examples and formulas were chosen
after inspecting the broader results, so they are diagnostics, not an
independent test set:

```sh
python3 scripts/benchmarks/probe_openbind_stopping.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site-packages \
  --output /tmp/openbind-stopping-probe.json
```

### Three-version same-start comparison

A separate post-hoc comparison extends the same-start probe to all 76 exposed
molecules: one RDKit 2025 ETKDGv3 conformer per molecule, seed 42, was supplied
by atom index to chematic 1.3.3, RDKit 2025.09.3 and RDKit 2026.03.6. Each
optimizer used MMFF94 and at most 1,000 iterations. A single RDKit 2025.09.3
scorer measured the energy and Cartesian gradient at every final structure.
All three arms reported convergence for all 76 cases.

| Common-scorer result | chematic 1.3.3 | RDKit 2025.09.3 | RDKit 2026.03.6 |
| --- | ---: | ---: | ---: |
| Median gradient L2 norm, kcal mol⁻¹ Å⁻¹ | 0.005829 | 0.000736 | 0.005790 |
| 90th percentile gradient norm | 0.009889 | 0.001395 | 0.009665 |
| Maximum gradient norm | 0.015763 | 0.001717 | 0.015763 |
| Meets recomputed 2025-style criterion | 0 / 76 | 76 / 76 | 0 / 76 |
| Meets recomputed 2026-style criterion | 76 / 76 | 76 / 76 | 76 / 76 |

Percentiles use the nearest observed value. The median absolute difference
between chematic and RDKit 2026 gradient norms was 8.47e-9, while the maximum
was 0.0040512; the outputs are close on many cases but are not identical in all
cases. Common-scorer final energies differed by at most 6.14e-7 kcal/mol between
those arms and 8.43e-6 kcal/mol between chematic and RDKit 2025. This provides
stronger evidence that the original gradient gap reflects the version-specific
stopping rules on this series, although the probe does not instrument internal
exit reasons. It does not establish a general conformer-quality ranking.

The script verifies the SHA-256 of each published macOS arm64 Python 3.13 wheel
and checks all installed wheel files except RECORD: 50 chematic, 969 RDKit
2025, and 973 RDKit 2026 files. The two RDKit wheels came from PyPI. Python,
NumPy and OS libraries are shared dependencies and are not checked by the
wheel verifier. All three versions run in separate processes; the common scorer
runs in the parent. `posthoc-versions.json` records each molecule, status,
energy, gradient, both recomputed criteria, script and wheel hashes. Reproduce
with RDKit 2025.09.3 in the parent:

```sh
PYTHONPATH=/path/to/rdkit2025/site python3 -s scripts/benchmarks/probe_openbind_versions.py \
  --chematic-wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site \
  --rdkit-2025-wheel /path/to/rdkit-2025.9.3-cp313-cp313-macosx_11_0_arm64.whl \
  --rdkit-2025-site /path/to/rdkit2025/site \
  --rdkit-2026-wheel /path/to/rdkit-2026.3.6-cp313-cp313-macosx_11_0_arm64.whl \
  --rdkit-2026-site /path/to/rdkit2026/site --output /tmp/openbind-versions.json
```

## Post-hoc intramolecular geometry screen

A second rerun of the 76-molecule, five-conformer, 1,000-iteration diagnostic
checked simple intramolecular geometry with the existing
`scripts/benchmarks/platinum_geometry.py` screen. Both arms were scored by the
same RDKit 2025.09.3 build. These checks use UFF parameters and van der Waals
radii, rather than the MMFF94 energy used by the optimizers; they still depend
on RDKit and are not an independent experimental measurement. This is not a
PoseBusters evaluation and uses different, deliberately broad thresholds:

- Bond lengths more than 50% above or below UFF equilibrium values are flagged.
- Angles differing by more than 35° from UFF equilibrium values are flagged;
  the screen uses 60° and 90° as references for three- and four-member rings.
- Heavy-atom pairs separated by more than two bonds are flagged when closer than
  0.65 times the sum of their van der Waals radii.

| Result | chematic 1.3.3 | RDKit 2025.09.3 |
| --- | ---: | ---: |
| Finite optimized conformers | 380 / 380 | 380 / 380 |
| Conformers with flagged bonds | 0 / 380 | 0 / 380 |
| Conformers with flagged angles | 0 / 380 | 0 / 380 |
| Conformers with flagged heavy-atom clashes | 0 / 380 | 0 / 380 |

Per molecule, all bonds and all atom-centered angles had available UFF
parameters; the number of heavy-atom pairs checked ranged from 177 to 506.
For every candidate molecule the indexed element, charge, isotope, bond and
atom-order graph was checked against the scoring graph. The rerun also matched
the prior 1,000-iteration per-molecule minimum common-MMFF energy within
1e-7 kcal/mol. The geometry results for all 760 conformers repeated exactly in
an earlier run. The companion checker tests include deliberately distorted and
non-finite examples.

These are correlated conformers from 76 related, exposed molecules. Passing
these generous thresholds cannot establish experimental accuracy, exact
stereochemistry, absence of all clashes, a local energy minimum, or performance
on independent molecules. UFF equilibrium rules and the clash criterion are
proxies, not a chemical correctness oracle. See `posthoc-geometry.json` for
per-conformer counts, input hashes, checker hashes and candidate wheel identity.

```sh
python3 scripts/benchmarks/audit_openbind_geometry.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site-packages \
  --rdkit-site /path/to/rdkit2025/site-packages --output /tmp/openbind-geometry.json
```
