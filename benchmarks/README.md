# chematic benchmark records

This directory stores versioned evidence, not timeless product claims. Every
result is limited to its named artifact or source revision, comparator, corpus,
host, runtime, options, and timed boundary.

Start with the [benchmark method](../docs/reference/benchmark.md). Use the
[complete inventory](archive-index.md) only when you need a historical record.

## Headline speed results

| Question | Record | Result |
|---|---|---|
| How fast are 100 SMARTS patterns over one million ChEMBL molecules? | [Million SMARTS](2026-12-08-million-smarts/README.md) ([#1734](https://github.com/kent-tokyo/chematic/pull/1734)) | chematic 1.3.1 18.6 s, RDKit 2026.9.3 389.4 s (~21×), COSMolKit 0.6.5 399.3 s; batch `SmartsSet` call vs per-pattern calls |
| How fast is Morgan radius-2 fingerprint generation over the same million SMILES? | [Million Morgan](2026-12-08-million-morgan/README.md) ([#1733](https://github.com/kent-tokyo/chematic/pull/1733)) | 9.0 s vs RDKit 77.7 s (~8.6×), COSMolKit 63.4 s |
| How fast is TPSA over the same million SMILES? | [Million TPSA](2026-12-08-million-tpsa/README.md) ([#1732](https://github.com/kent-tokyo/chematic/pull/1732)) | 6.0 s vs RDKit 2025.09.3 57.1 s (~9.5×), COSMolKit 53.9 s |

All three are single-thread runs on one Apple M4 with published wheels and
identical outputs across packages. Quote them as "fastest of the three packages
compared on these workloads", not as an overall toolkit ranking. The
[speed comparison page](../docs/reference/speed-comparison.md) also lists
workloads where another tool is faster.

## Current entry points

One record per question, grouped by topic. Each record states its own corpus,
host and limits; read those before quoting a number. Records added since the
last release are listed one per file in [`entries/`](entries/README.md), and
everything else is in the [inventory](archive-index.md).

### Overall comparison with RDKit

| Question | Record | Scope |
|---|---|---|
| Does enlarging the torsion candidate pool keep the smaller search's minimum? | [Torsion pool retention](2026-12-04-torsion-pool-retention.md) | 13 ChEMBL development molecules, seed 42, macOS arm64, RDKit 2026.9.3 |
| What energy does BFGS report when it stops before a trial step? | [BFGS stop before trial](2026-12-04-bfgs-no-trial.md) · [ETKDG data](2026-12-04-bfgs-no-trial-etkdg.json) | Targeted MMFF minimizer cases and seeded ETKDG on macOS arm64 |
| What bonds are inferred from the same neutral generated XYZ geometries? | [XYZ bond inference](2026-12-04-hub-xyz-bonds.md) | 200 RDKit-generated geometries; published chematic 1.2.13, Open Babel 3.2.1 and RDKit 2026.9.3 on macOS arm64 |
| Did the current public Python artifacts pass chemistry gates? | [v1.2.2 recovery run](https://github.com/kent-tokyo/chematic/actions/runs/44887442455) | Eleven hosted chemistry jobs; pass/fail evidence, not a speed result or retained row packet |
| Does seeded ETKDG reproduce RDKit 2026.9.3 coordinates, and how does the 3D slow tail compare on macrocycles and bridged, cage and small-ring molecules? | [ETKDG parity and 3D tail](2026-12-03-etkdg-parity.md) | One Linux x86-64 host; published 1.2.10/1.2.12, RDKit 2026.9.3, COSMolKit 0.6.5 and the RDKit 2026.09.3 port branch |
| Are dative bond direction and atom labels retained in hub SDF output? | [Hub V3000 dative bonds](2026-12-04-hub-dative-v3000.md) | Six simple 2D/3D examples and seven CTfile fixtures, macOS arm64 |
| What CTfile information does the conversion hub retain on annotated, charged, isotopic and stereochemical fixtures? | [CTfile information retention](2026-12-04-hub-ctfile-loss.md) | Seven fixtures; published chematic 1.2.13, Open Babel 3.2.1 and RDKit 2026.9.3 on macOS arm64 |
| Which seeded ETKDG cases differ on macOS arm64? | [Wheel comparison](2026-12-04-etkdg-macos-wheel-cases.md) · [case data](2026-12-04-etkdg-macos-wheel-cases.json) | Published chematic 1.2.13 and RDKit 2026.9.3 wheels; 492 embeddings |
| Are explicit PDB charges retained by the conversion hub? | [PDB charge retention](2026-12-04-hub-pdb-charge.md) | One charged PDB fixture compared with Open Babel on macOS arm64 |
| How does negative-energy BFGS convergence compare with RDKit? | [BFGS convergence](2026-12-04-bfgs-negative-energy.md) · [case data](2026-12-04-bfgs-negative-energy.json) · [first-step data](2026-12-04-mmff-first-step.json) | Shared-coordinate MMFF94 comparison and seeded ETKDG on macOS arm64 |
| Does the 3D V2000 writer retain explicit valence and hydrogen counts? | [3D V2000 valence](2026-12-04-v2000-3d-valence.md) | Charged fixture and 194 RDKit-generated structures, macOS arm64 |
| Do Morgan fingerprint densities match RDKit for the tested ferrocene derivative? | [Ferrocene Morgan density](2026-12-04-morgan-density-ferrocene.md) | Targeted fingerprint checks and 10k descriptor differential on macOS arm64 |
| How much faster are repeated SMARTS, library construction, replacement and several fingerprints on `main` than the 1.2.11 wheel? | [SMARTS, library, replacement](../docs/benchmarks/2026-12-02-speed-paired/README.md) · [pharmacophore, Bertz, MHFP](../docs/benchmarks/2026-12-02-three-fingerprints/README.md) · [MAP4, Layered, MACCS](../docs/benchmarks/2026-12-02-map4-layered-maccs/README.md) | 3,000-row ChEMBL and NCI samples, 20 paired fresh-process runs, CPython 3.12 macOS arm64, one thread; identical outputs, source candidates not published wheels |
| Does `Mol.rdkit_descriptors()` reproduce RDKit's 217-descriptor `CalcMolDescriptors`? | [RDKit descriptor list](2026-12-03-rdkit-descriptor-list.md) | rdkit-js 10k, source build versus RDKit 2026.9.3 on Linux x86-64, 1e-6 tolerance |
| Where do ETKDG coordinates diverge across wheel targets? | [macOS bounds and stages](2026-12-04-etkdg-wheel-bounds.md) · [case data](2026-12-04-etkdg-wheel-bounds.json) · [emulated Linux x86-64](2026-12-04-etkdg-linux-x86-wheel.md) | Published wheels, shared-input force-field probes and local source experiments |
| How often do chematic's CIP labels, stereoisomer counts and stereoisomer enumeration differ from RDKit? | [Stereo differential](2026-12-03-stereo-rdkit-differential.md) | rdkit-js 10k, stress-v1 and 10,349 derived stereoisomers; published 1.2.12 and candidate versus RDKit 2026.9.3 on Linux x86-64 |
| Does V2000 preserve explicitly unknown double-bond stereo? | [Unknown double-bond stereo](2026-12-04-v2000-unknown-stereo.md) | 195 3D CTfile inputs compared with RDKit 2026.09.3 on macOS arm64 |
| Does MCS with ring-only matching agree with RDKit `rdFMCS.FindMCS` on atom and bond counts? | [MCS ring constraints](2026-12-01-mcs-ring-constraints.md) | 30 pairs in both orders, published 1.2.11 and candidate versus RDKit 2026.9.3 on macOS arm64 |
| How do the published chematic 1.2.11 and RDKit 2026.9.3 Python packages compare for common migration tasks? | [Python migration 1.2.11](2026-12-01-python-migration-v1211.md) | rdkit-js 10k corpus, CPython 3.12 macOS arm64, one run |
| Does published 1.2.10 match RDKit 2026.9.3 on 3D for molecules its 3D work never used (reference poses, macrocycles, constrained embedding)? | [3D unseen sets](2026-11-30-3d-unseen-v1210.md) | 210 ligands with reference poses and 66 macrocycle/flexible molecules, one host, single thread |
| How fast are the v1.2.2 published Python artifacts? | [five-package comparison](2026-11-21-v122-published-comparison.md) | One macOS arm64 host; matching outputs and limited MCS cases |
| What changed in the 47 Cleanup rows? | [row audit](2026-11-21-cleanup-v122-regression-audit.md) | Released wheel and source candidates; not all chemical differences independently adjudicated |
| What is the latest durable cross-platform wheel packet? | [v1.1.3 artifact packet](2026-10-14-v113-published-artifact-packet.md) | Four exact PyPI wheels; later hosted runs and npm are separate |
| What is the broadest published RDKit speed packet? | [v1.0.42 comparison](2026-10-11-v1042-published-rdkit-packet.md) | Historical exact artifacts; do not transfer ratios to current releases |
| What public-wheel descriptor result is reproducible? | [v1.1.8 Labute ASA](2026-10-19-v118-published-labute-asa-cosmolkit.md) | One macOS arm64 wheel, host, descriptor, and corpus |
| What are the latest standardization counts? | [Cleanup](2026-10-22-rdkit-cleanup-metal-aromaticity.md) · [Reionize](2026-10-22-rdkit-reionize-in-memory-stereo.md) | Source evidence against RDKit 2026.09.1; not v1.2.0 package evidence |
| Is MCS input-order independent and are incomplete searches explicit? | [stereo parity](2026-10-22-mcs-stereo-neighbor-parity.md) · [resource status](2026-10-21-mcs-non-induced-order-status.md) | Focused source cases; broad FMCS parity remains open |
| Does a relaxed-comparator MCS query re-match every input? | [observed query alternatives](2026-10-25-rdkit-mcs-query-alternatives.md) · [Python/WASM SMARTS output](2026-10-25-rdkit-mcs-smarts-output.md) | Source API and focused round trips; charge/isotope/chirality constraints and broad FMCS parity remain open |
| Did the v1.2.1 priority fixes survive unused data? | [priority follow-ups and holdout v2](2026-10-24-v121-priority-followups.md) · [machine summary](2026-10-24-v121-priority-followups.json) | MCS speed and Cleanup parity improved; frozen MCS/3D residuals remain explicit |
| What is the current reaction/R-group boundary? | [workflow packet](2026-10-18-rdkit-workflows-followup.md) · [automatic columns](2026-10-22-rdkit-rgroup-auto-columns.md) | Bounded fixtures; symmetric-ring residuals remain |
| Can the quality ETKDG/MMFF search retry unfinished conformers, prefer distinct shapes, and recheck convergence? | [Unfinished retry](2026-12-05-quality-retry.md) · [Diversity preference](2026-12-05-quality-diversity.md) · [Gradient check](2026-12-05-quality-gradient-check.md) | Opt-in quality-search controls; focused regressions and development comparisons, not a global-minimum or stereo guarantee |
| Are checked-ensemble energies evaluated at the returned coordinates? | [Checked ensemble energy](2026-12-04-checked-ensemble-energy.md) | Focused regression and 54-molecule sample on macOS arm64; no general quality or speed claim |
| What is the current 3D/MMFF boundary? | [ChEMBL torsion follow-up](2026-10-25-rdkit-torsion-ring-and-3d-audit.md) · [adaptive stereo follow-up](2026-10-25-rdkit-search-adaptive-stereo.md) · [holdout v2](2026-10-24-v121-priority-followups.md) · [MMFF94 atom typing](2026-10-24-mmff94-fullerene-typing-rdkit.md) · [torsion-search follow-up](2026-10-24-etkdg-torsion-search-rdkit.md) · [alignment and ETKDG follow-up](2026-10-24-3d-alignment-etkdg-followup.md) | v2 separates embedding success from coordinate parity; source MMFF94 types match RDKit on fixed corpora, while broad package and equal-compute claims remain open |
| Do bridged, cage, small-ring and macrocycle ensembles match RDKit? | [3D by category](2026-11-29-3d-categories-v128.md) | 55 hand-picked molecules, published 1.2.8 versus RDKit 2026.09.2 on one host; RDKit as reference, not experimental structures |
| Does core-constrained embedding (`coordMap`, `ConstrainedEmbed`) match RDKit? | [Core-constrained embedding](2026-11-30-coord-map-embed.md) | 12 molecule–core pairs, branch build versus RDKit 2026.09.2 on one host |
| How fast is matching many SMARTS against many molecules with `SmartsSet`, and does it reproduce RDKit hit-for-hit? | [SMARTS sets](2026-11-30-smarts-set.md) | 50,000 reaction-template SMARTS x 1,000 reactants plus PAINS/Brenk alerts, branch build versus RDKit 2026.09.2 on one 4-vCPU host |
| Which of many reaction templates can act on each molecule or pool, and does `ReactionTemplateSet` reproduce RDKit's `IsMoleculeReactant`? | [Reaction template sets](2026-12-03-reaction-template-set.md) | 51,562 USPTO reaction templates x 1,000 reactants, branch build versus RDKit 2026.09.3 on one 4-vCPU host |
| How does conformer recovery compare on experimental structures? | [Platinum development baseline](2026-11-21-platinum-development-baseline.md) and [holdout protocol](2026-11-22-platinum-holdout-protocol.md) and [PDB macrocycle evaluation](2026-11-22-macrocycle-pdb-evaluation.md) | Development and fixed-candidate holdouts on named source wheels and hosts; the timed acceptance deadline does not interrupt attempts and published-wheel verification remains open |
| Are the current fingerprint and USR residuals resolved? | [substituted cyclopropane audit](2026-10-25-rdkit-torsion-ring-and-3d-audit.md) · [search and fingerprint regression](2026-10-25-rdkit-search-adaptive-stereo.md) · [aromatic ring triple and same-coordinate USR](2026-10-25-rdkit-core-usr-accuracy.md) · [machine fingerprint packet](2026-10-25-rdkit-core-usr-accuracy.json) | Five 2048-bit fingerprints exact on three fixed corpora; USR matches on 24 fixed coordinate sets, not conformer-quality evidence |
| How does file interchange compare with Open Babel? | [comparison scope](../docs/reference/openbabel-file-io.md) · [SDF follow-up](2026-10-14-openbabel-sdf-read-followup.md) | Semantic equality is required before speed ranking |
| How does browser/WASM Morgan compare? | [three-browser packet](2026-10-03-v1030-published-linux-three-browser-paired20.md) | Published v1.0.30 npm artifacts on one hosted environment |
| Where are COSMolKit comparisons? | [0.5 comparison](2026-10-10-cosmolkit-050.md) · [seeded ETKDG](2026-10-09-cosmolkit-parity-2.md) | Source-built operation evidence, not universal superiority |
| How do the latest published wheels compare with RDKit and COSMolKit? | [v1.2.13 comparison](2026-12-05-v1213-published-comparison.md) | Descriptors, search, SMARTS sets, 3D, MCS; one Linux host |
| How do the published packages compare for common migration tasks? | [Python migration 1.2.11](2026-12-01-python-migration-v1211.md) | rdkit-js 10k, macOS arm64 |
| How much faster is `main` than the 1.2.11 wheel on SMARTS, libraries and fingerprints? | [SMARTS, library, replacement](../docs/benchmarks/2026-12-02-speed-paired/README.md) · [three fingerprints](../docs/benchmarks/2026-12-02-three-fingerprints/README.md) · [MAP4, Layered, MACCS](../docs/benchmarks/2026-12-02-map4-layered-maccs/README.md) | Source build vs wheel, identical output |

### Search, MCS and reactions

| Question | Record | Scope |
|---|---|---|
| Does `SmartsSet` reproduce RDKit hit-for-hit, and how fast is it? | [SMARTS sets](2026-11-30-smarts-set.md) | 50,000 reaction-template SMARTS × 1,000 reactants, PAINS |
| Does `ReactionTemplateSet` reproduce RDKit's `IsMoleculeReactant`? | [Reaction template sets](2026-12-03-reaction-template-set.md) | 51,562 USPTO templates |
| Does ring-only MCS agree with RDKit `FindMCS`? | [MCS ring constraints](2026-12-01-mcs-ring-constraints.md) | 30 pairs, both orders |
| Is MCS input-order independent, and are relaxed queries valid? | [stereo parity](2026-10-22-mcs-stereo-neighbor-parity.md) · [query alternatives](2026-10-25-rdkit-mcs-query-alternatives.md) | Focused source cases |
| What is the reaction / R-group boundary? | [workflow packet](2026-10-18-rdkit-workflows-followup.md) · [automatic columns](2026-10-22-rdkit-rgroup-auto-columns.md) | Bounded fixtures |

### Descriptors, fingerprints, stereo and standardization

| Question | Record | Scope |
|---|---|---|
| Does `rdkit_descriptors()` reproduce RDKit's 217 descriptors? | [RDKit descriptor list](2026-12-03-rdkit-descriptor-list.md) | rdkit-js 10k, Linux |
| How often do CIP labels and stereoisomer enumeration differ from RDKit? | [Stereo differential](2026-12-03-stereo-rdkit-differential.md) | rdkit-js 10k, stress set, 10,349 stereoisomers |
| Do Morgan densities match RDKit for ferrocene? | [Ferrocene Morgan density](2026-12-04-morgan-density-ferrocene.md) | Targeted checks |
| Are fingerprint and USR residuals resolved? | [core and USR accuracy](2026-10-25-rdkit-core-usr-accuracy.md) | Focused source cases |
| What are the latest Cleanup and Reionize counts? | [Cleanup](2026-10-22-rdkit-cleanup-metal-aromaticity.md) · [Reionize](2026-10-22-rdkit-reionize-in-memory-stereo.md) · [47-row audit](2026-11-21-cleanup-v122-regression-audit.md) | RDKit 2026.09.1, source |

### 3D and force fields

| Question | Record | Scope |
|---|---|---|
| Does seeded ETKDG reproduce RDKit coordinates, and how slow is the tail? | [ETKDG parity and 3D tail](2026-12-03-etkdg-parity.md) · [macOS cases](2026-12-04-etkdg-macos-wheel-cases.md) | Linux and macOS, RDKit 2026.9.3 |
| Does 3D match RDKit on molecules the 3D work never used? | [3D unseen sets](2026-11-30-3d-unseen-v1210.md) | 210 reference poses, macrocycles, constrained embedding |
| Do bridged, cage, small-ring and macrocycle ensembles match RDKit? | [3D by category](2026-11-29-3d-categories-v128.md) | 55 molecules, published 1.2.8 |
| Does core-constrained embedding match RDKit? | [Core-constrained embedding](2026-11-30-coord-map-embed.md) | 12 molecule–core pairs |
| How does conformer recovery compare on crystal structures? | [Platinum holdout](2026-11-22-platinum-holdout-protocol.md) · [baseline](2026-11-21-platinum-development-baseline.md) · [PDB macrocycles](2026-11-22-macrocycle-pdb-evaluation.md) | Source-built wheels; summary at top of the holdout record |
| How does BFGS behave near negative energy or before a trial step? | [BFGS convergence](2026-12-04-bfgs-negative-energy.md) · [stop before trial](2026-12-04-bfgs-no-trial.md) | Targeted MMFF cases |
| Are checked-ensemble energies evaluated at the returned coordinates? | [Checked ensemble energy](2026-12-04-checked-ensemble-energy.md) | Regression plus 54 molecules |
| What is the older 3D/MMFF boundary? | [torsion and ring audit](2026-10-25-rdkit-torsion-ring-and-3d-audit.md) · [holdout v2](2026-10-24-v121-priority-followups.md) | October 2026 source |

### File formats

| Question | Record | Scope |
|---|---|---|
| What CTfile information does the conversion hub keep? | [CTfile retention](2026-12-04-hub-ctfile-loss.md) · [SDF source](2026-12-04-hub-sdf-source.md) · [PDB charges](2026-12-04-hub-pdb-charge.md) | Fixtures vs Open Babel, macOS |
| Which bonds are inferred from XYZ geometries? | [XYZ bond inference](2026-12-04-hub-xyz-bonds.md) | 200 geometries vs Open Babel and RDKit |
| Does V2000 keep valence, H counts and unknown double-bond stereo? | [3D valence](2026-12-04-v2000-3d-valence.md) · [unknown stereo](2026-12-04-v2000-unknown-stereo.md) | ~195 CTfiles vs RDKit |
| How does file interchange compare with Open Babel? | [comparison scope](../docs/reference/openbabel-file-io.md) · [SDF follow-up](2026-10-14-openbabel-sdf-read-followup.md) | Semantic equality before speed |

### Historical packets

| Question | Record | Scope |
|---|---|---|
| Older published-wheel packets | [v1.2.2](2026-11-21-v122-published-comparison.md) · [v1.1.3 artifacts](2026-10-14-v113-published-artifact-packet.md) · [v1.1.8 Labute ASA](2026-10-19-v118-published-labute-asa-cosmolkit.md) · [v1.0.42 RDKit](2026-10-11-v1042-published-rdkit-packet.md) | Exact old artifacts; do not transfer ratios |
| Browser/WASM Morgan | [three-browser packet](2026-10-03-v1030-published-linux-three-browser-paired20.md) | Published v1.0.30 npm |
| COSMolKit source comparisons | [0.5 comparison](2026-10-10-cosmolkit-050.md) · [seeded ETKDG](2026-10-09-cosmolkit-parity-2.md) | Source builds |
| Published chemistry gates | [v1.2.2 recovery run](https://github.com/kent-tokyo/chematic/actions/runs/44887442455) | Eleven hosted jobs, pass/fail |

The [validation report](../docs/reference/validation.md) summarizes current
correctness boundaries. The inventory keeps older experiments discoverable
without making this page a second changelog.

## What counts as a speed win

A lane is ranked only when:

1. both engines perform the same declared work;
2. outputs satisfy the stated exact, numeric, or semantic contract;
3. failures, refusals, unsupported rows, and skipped work remain visible;
4. repeated paired measurements support the result; and
5. artifact, corpus, runtime, host, and raw samples are recorded.

Parse-inclusive, first-use, and prepared/reuse timings answer different
questions. Source results are never relabelled as registry-package results.

## Retention policy

Keep current release evidence, frozen inputs, compact machine-readable results,
and records referenced by CI, tests, release metadata, or active docs. Remove
copied wheels, source archives, build trees, and large intermediate output once
their summarized experiment is retired. On 2026-10-23, 88 unreferenced
intermediate records through 2026-10-09 were removed after confirming that all
of them remain available in the immutable `v1.0.41` tag. Git history and release
tags, rather than the active directory, are the archive for retired material.

A retained historical record is not evidence about current source.

## Adding or changing a record

- Put the conclusion, limits, exact command, revisions, artifact/corpus hashes,
  host, and validation rule in the dated Markdown record.
- Keep compact raw data beside the summary when it is needed to reproduce the
  calculation.
- Index a new record by adding one file, `entries/<record-stem>.md`, holding
  its table row (same columns as *Current entry points*). Do not edit the table
  above in feature pull requests: parallel edits to it conflict and force a full
  CI re-run. Release-prep folds `entries/` into the table.
- Every retained root-level record must be linked from this file,
  `archive-index.md`, or a file under [`entries/`](entries/README.md).
- Run `python3 scripts/checks/check_benchmark_index.py` after changes.
- Do not infer universal accuracy or speed from one corpus, host, or API lane.
