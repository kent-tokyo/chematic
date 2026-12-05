# chematic benchmark records

This directory stores versioned evidence, not timeless product claims. Every
result is limited to its named artifact or source revision, comparator, corpus,
host, runtime, options, and timed boundary.

Start with the [benchmark method](../docs/reference/benchmark.md). Use the
[complete inventory](archive-index.md) only when you need a historical record.

## Current entry points

One record per question, grouped by topic. Each record states its own corpus,
host and limits; read those before quoting a number. Records added since the
last release are listed one per file in [`entries/`](entries/README.md), and
everything else is in the [inventory](archive-index.md).

### Overall comparison with RDKit

| Question | Record | Scope |
|---|---|---|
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
