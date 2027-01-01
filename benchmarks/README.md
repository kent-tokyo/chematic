# chematic benchmark records

This directory stores versioned evidence, not timeless product claims. Every
result is limited to its named artifact or source revision, comparator, corpus,
host, runtime, options, and timed boundary.

The [benchmark method](../docs/reference/benchmark.md) explains the rules. The
[inventory](archive-index.md) lists every record, including historical ones.
Correctness that is proved in Lean rather than measured is listed on the
[formal verification page](../docs/reference/formal-verification.md).

## Headline speed results

| One million ChEMBL 36 SMILES, including parsing | chematic 1.3.14 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 17.20 s | 515.98 s | 30.0× |
| Morgan fingerprint (radius 2, 2,048 bits) | 10.26 s | 102.21 s | 10.0× |
| TPSA | 6.14 s | 78.98 s | 12.9× |

[Measurement record](2026-12-26-wheel-1314/README.md) · [Speed comparison](../docs/reference/speed-comparison.md)

Median of three runs of the published wheels on one GitHub-hosted Linux machine,
one thread. All 100 million SMARTS decisions and all Morgan fingerprints matched.
TPSA values agreed within 1e-9. SMARTS used one batch call per molecule for chematic
and 100 individual calls for RDKit.

## Latest results against RDKit

One record per question. Unless a row says otherwise, the molecules were unseen:
they were selected by a rule fixed before the run. RDKit is 2026.09.3. Most rows
measure source builds; each record names its exact version, corpus and host.

| Question | Result | Record |
|---|---|---|
| Do SMARTS and MCS match with default settings? | 2,458,000 SMARTS pairs and 600 MCS calls on 2,000 ChEMBL molecules: 0 differences | [SMARTS and MCS holdout](2026-12-16-smarts-mcs-holdout/README.md) |
| Does MCS match with FMCS options set? | 2,412 comparisons: 0 mismatches | [MCS options v2](2026-12-08-mcs-rdkit-options-v2/README.md) |
| Do CIP, stereocentres, isomers and CXSMILES match? | 1,201 PDB components: 0 differing molecules in every default lane | [Stereo holdout v3](2026-12-07-stereo-holdout-v3/README.md) |
| Do CDX, CDXML and MOL rewrites keep stereo? | 710 PDB molecules: 13 differed in 1.3.2, 0 after the fix | [Drawing-format stereo](2026-12-08-drawing-format-stereo-holdout/README.md) |
| Do reaction templates give `RunReactants` products? | 308,380 USPTO-50k training applications (development set): 0 differences | [USPTO-50k templates](2026-12-08-uspto-template-rdkit-parity/README.md) |
| Do fingerprints, descriptors and standardization match? | rdkit-js 10k and unseen sets: 0 unexplained mismatches; 10,000,949 PubChem rows: 0 Morgan differences | [Parity](2026-12-08-standardize-fingerprint-rdkit-parity/README.md) · [PubChem rescan](2026-12-08-pubchem-residuals/README.md) |
| Do 3D descriptor vectors match? | Every value identical on two held-out sets | [3D descriptors](2026-12-08-rdkit-3d-descriptors/README.md) |
| Do seeded ETKDG and MMFF94 give RDKit's coordinates? | 299 PDB ligands: identical on Linux and Windows. macOS arm64 differed there, and has since been fixed: identical on a 492-molecule development sample | [3D holdout v7](2026-12-16-3d-pdb-holdout-v7/README.md) · [macOS arm64](2026-12-16-macos-arm64-3d-parity/README.md) |
| Do UFF and RMSD alignment give RDKit's results? | 297 molecules with UFF and 300 aligned (development set): 0 differences | [3D programs](2027-01-01-compat-3d/README.md) |
| Do conformers recover crystal poses as well? | 299 ligands, 3 seeds, top-1/5/10 within 1 Å: 353/573/612, the same as RDKit with the same recipe; RDKit's default recipes reach at most 346/554/608 | [3D holdout v7](2026-12-16-3d-pdb-holdout-v7/README.md) |
| Are 2D and reaction drawings as clean? | 5,997 PubChem molecules drawn cleanly: 5,893 vs RDKit 5,864 and Indigo 5,853. 4,894 reactions drawn consistently: 4,708 vs 533 and 961 | [Depiction holdout](2026-12-09-depiction-holdout/RESULTS.md) |

## Other current results

| Question | Result | Record |
|---|---|---|
| How fast is similarity search at 10 million rows? | One thread, threshold 0.7: median 10.8 ms vs FPSim2 161.8 ms and RDKit 2,552 ms, with identical hits. One hosted Linux runner, 20 queries | [Portable 10M search](2026-12-22-portable-search-and-torsions.md) · [1M and 10M scale](2026-12-17-search-scale/README.md) |
| How does speed compare across toolkits? | Published 1.3.14 wheel against RDKit, Open Babel, Indigo, CDK, FPSim2 and chemfp on ChEMBL molecules: fastest in all 17 operations, by 1.23× to 57.6×. One run on one host | [Toolkit comparison](2026-12-26-toolkit-landscape-1314.md) |
| Do simulation trajectories read like MDAnalysis and mdtraj? | 20 real XTC, TRR and DCD files: 18 equal by default; 2 DCD files need their cell convention named, then agree | [Trajectory files](2026-12-10-trajectory-real-files/README.md) |
| Does the space-group table match COD symmetry lists? | 1,132 crystals compared: 0 different cells | [Space-group check](2026-12-11-space-group-cod-check/RESULT.md) |
| Is 3D SDF reading as fast as in 1.3.10? | Yes; MOL to SMILES conversion takes about 0.56× the time | [3D SDF read speed](2026-12-22-sdf-read-speed.md) |

## Known gaps

- **Repeated MCS search is slower than in 1.2.13** on benzene/toluene (1.6× the
  time) and the three-input case (1.2×). It is still 2.4–7.5× faster than RDKit
  on all five. [Record](2026-12-26-wheel-1314/README.md)
- **Replacing substructures got slower.** On ChEMBL, 1.3.14 takes 9% longer than
  1.3.12 and 20% longer than 1.2.13, and is still 5.8× faster than RDKit.
  [Record](2026-12-26-wheel-1314/README.md)
- **Canonical SMILES in 1.3.14** is about 12% slower than in 1.3.13. Version
  1.3.15 fixes this; the tables above still show 1.3.14.
- **Molecules from crystal CIFs.** The moiety formula agreed on 78.4 % of 264
  checkable COD files, below the 90 % target. Open Babel reached 53.2 % of the
  231 it could read. [Record](2026-12-12-cif-molecules-cod-holdout-v3/RESULT.md)
- **Stereo in format conversion.** On 9,609 conversion checks of unseen PDB
  ligands there were no flips, but one phosphorus centre was labelled where the
  protocol expects none (2 checks), so its first criterion was not met. RDKit
  assigns the same label. [Record](2026-12-22-stereo-pdb-holdout-2016h2/RESULTS.md)
  A later run on 2015 H2 ligands (8,978 checks) again had no flips and two
  false assignments, the same as 1.3.13.
  [Record](2026-12-24-stereo-pdb-holdout-2015h2/RESULTS.md)
  On 2014 H2 ligands (8,160 checks) there were no flips and no false assignments,
  and three stereo losses, the same as 1.3.14.
  [Record](2026-12-25-stereo-pdb-holdout-2014h2/RESULTS.md)
- **CIP Validation Suite VS254.** 12 of 6,378 rewrite conditions lose stereo on
  one drawing with two bonds about 1 degree apart, which RDKit and InChI also
  read as no stereo. [Record](2026-12-24-cipvs-vs254-limit.md)
- **Narrow forks in 2D drawings.** 38 molecules in the depiction holdout, against
  2 for RDKit and 4 for Indigo. A later change lowered the count from 32 to 21 on
  the same, now exposed, molecules. [Record](2026-12-14-stereo-fork-regression.md)
- **Similarity index size and memory.** At 10 million rows the index file is
  1.64 GB against FPSim2's 1.31 GB, and peak memory 3.37 GiB against 3.29 GiB.
  [Record](2026-12-22-portable-search-and-torsions.md)

## Background by topic

Focused and older records that still answer a question not covered above.

| Topic | Records |
|---|---|
| Published wheels | [v1.3.14, all lanes](2026-12-26-wheel-1314/README.md) · [v1.3.5 on an Apple M4](2026-12-13-wheel-135/README.md) · [1.3.4 source builds against six toolkits](2026-12-09-toolkit-landscape/README.md) · [Python migration 1.2.11](2026-12-01-python-migration-v1211.md) · [browser Morgan 1.0.30](2026-10-03-v1030-published-linux-three-browser-paired20.md) |
| Search and MCS | [SMARTS sets](2026-11-30-smarts-set.md) · [MCS ring constraints](2026-12-01-mcs-ring-constraints.md) · [MCS node budgets](2026-12-13-mcs-node-budget/README.md) · [MCS query alternatives](2026-10-25-rdkit-mcs-query-alternatives.md) |
| Reactions | [Reaction template sets](2026-12-03-reaction-template-set.md) · [workflow fixtures](2026-10-18-rdkit-workflows-followup.md) · [R-group columns](2026-10-22-rdkit-rgroup-auto-columns.md) |
| Descriptors and fingerprints | [RDKit's 217 descriptors](2026-12-03-rdkit-descriptor-list.md) · [Avalon and TFD by platform](2026-12-09-cross-platform-rdkit-parity/README.md) · [core and USR accuracy](2026-10-25-rdkit-core-usr-accuracy.md) |
| Standardization | [Cleanup](2026-10-22-rdkit-cleanup-metal-aromaticity.md) · [Reionize](2026-10-22-rdkit-reionize-in-memory-stereo.md) · [47-row audit](2026-11-21-cleanup-v122-regression-audit.md) |
| 3D and force fields | [ETKDG parity and slow tail](2026-12-03-etkdg-parity.md) · [by structural category](2026-11-29-3d-categories-v128.md) · [unseen sets](2026-11-30-3d-unseen-v1210.md) · [core-constrained embedding](2026-11-30-coord-map-embed.md) · [Platinum holdout](2026-11-22-platinum-holdout-protocol.md) |
| File formats | [CTfile retention](2026-12-04-hub-ctfile-loss.md) · [XYZ bond inference](2026-12-04-hub-xyz-bonds.md) · [V2000 valence](2026-12-04-v2000-3d-valence.md) · [Open Babel comparison](../docs/reference/openbabel-file-io.md) |

Everything else is in the [inventory](archive-index.md). Records added since the
inventory was last rebuilt have a row in [`entries/`](entries/README.md).
The [validation report](../docs/reference/validation.md) covers release checks.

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
- Index a new record by adding one row file under [`entries/`](entries/README.md).
  Do not edit the tables above in a feature pull request: parallel edits
  conflict and force a full CI re-run.
- Run `python3 scripts/checks/check_benchmark_index.py` after changes. It fails
  on any record or directory that is not indexed.
- At release preparation, run the same command with `--write` to rebuild the
  inventory and clear `entries/`, then update the tables above if a newer record
  changes an answer.
- Do not infer universal accuracy or speed from one corpus, host, or API lane.
