# chematic roadmap

> Release line: **v1.3.17**. Changes on `main` since then are listed under [Unreleased](CHANGELOG.md#unreleased) and go into the next patch release.

chematic shares one Rust chemistry core across Rust, Python, Node and WASM. The priorities are correctness, explicit limits and reproducible evidence.

## Current position

- Selected SMILES/SMARTS, descriptor, fingerprint, search and MOL/SDF paths are stable. pKa/ADMET, IUPAC name generation, broad Markush/polymer support and rich CDXML editing remain bounded or experimental.
- 3D (ETKDGv3, MMFF94, UFF) is active work with RDKit-compatible defaults: embedding, MMFF convergence and declared stereo match RDKit 2026.09.2 on the [3D-by-category record](benchmarks/2026-11-29-3d-categories-v128.md), and restraints, RMS pruning and core-constrained embedding follow RDKit's APIs. On pre-registered unseen PDB sets, chematic and RDKit 2026.09.3 with the same distance-dependent dielectric return the same ensembles ([holdout v4](benchmarks/2026-12-09-3d-pdb-holdout-v4/README.md)). The opt-in basin first pick now only reorders the energy-first set and passed [holdout v6](benchmarks/2026-12-10-3d-pdb-holdout-v6/README.md) (top-1 290 vs 282, top-5/top-10 equal); the gain is about 1 % and one seed of three is behind, so 3D is reported as RDKit parity. Raw ETKDG coordinates are not bit-identical to RDKit for every molecule.
- 2D and reaction drawings passed a pre-registered holdout against RDKit and Indigo (fewer clashes and crossings on 5,997 PubChem molecules; consistent reactant/product layouts on 4,894 USPTO-50k reactions); narrow forks remain the one 2D measure where chematic trails ([record](benchmarks/2026-12-09-depiction-holdout/RESULTS.md)).
- MCS with RDKit FMCS options has zero mismatches on a pre-registered unseen set; McSplit was evaluated and not adopted. RDKit-compatible BRICS and RECAP match RDKit 2026.09.3 on 4,991 NCI rows, including Kekulé-drawn input. The earlier frozen v2 holdout is historical candidate evidence.
- Identifiers: standard IUPAC InChI/InChIKey now also builds for WASM (same strings as native on 19,999 molecules). The pure-Rust InChI is marked non-standard (`InChI=1/`, key ending `NA`) from 1.3.5; see the [InChI migration note](docs/reference/inchi-migration.md). Canonical SMILES of molecules with many symmetric E/Z units no longer explodes in time (one ChEMBL dendrimer 9 min to 4 ms, identical output).
- Cross-format meaning preservation is checked by format-specific contracts. Unsupported or lossy conversions report refusal or explicit loss.
- Experimental since 1.3.4: `chematic-trajectory` (XTC/TRR/DCD and other trajectory I/O, RMSD/RMSF, periodic geometry, RDF) and `chematic-surface` (volumetric grids and isosurfaces). Trajectory files of any size can now be streamed or indexed from Rust, Python and WASM; 18 of 20 MDAnalysisTests real files read like MDAnalysis and mdtraj by default (two DCDs need their cell convention named, [record](benchmarks/2026-12-10-trajectory-real-files/README.md)). The published 1.3.4 WASM package matched Node in Safari on macOS; iOS and other devices are unverified.
- Structural biology (mmCIF): atoms, residues, chains, CCD ligands, registered sequences, biological assemblies, contacts, superposition/RMSD, disulfides, metal coordination and secondary structure are implemented. Phases 1-3 of the [complex-structure plan](#structural-biology-plan) (one selection API, local environments, writing selections as mmCIF/PDB and ligands as SDF/JSON) are released in 1.3.5.
- Crystals: `cif_molecules` builds complete, symmetry-distinct molecules from small-molecule crystal CIFs (dative metal bonds, disorder parts, polymeric components reported separately), also from CIFs that declare only their space group, using a 564-setting space-group table equal to gemmi's ([space groups](docs/reference/space-groups.md)). On the pre-registered COD unseen set v2 it missed its targets (moiety agreement 87.0 % against ≥ 90 %, RDKit validity 89.4 % against ≥ 99 %; Open Babel 3.2.1 64.0 %), so it stays experimental; v1.3.6 adds decimal symmetry translations and fixes several metal coordination cases ([result](benchmarks/2026-12-10-cif-molecules-cod-holdout-v2/RESULT.md)).
- Data checks (new in 1.3.5): `chematic validate` for SDF files record by record (a CI workflow checks it on one million PubChem records against RDKit), `chematic convert --checked` for every format chematic reads back, `chematic diff` and `diff_molecules` for aspect-by-aspect comparison, and explanations of why a SMARTS query does not match. A pre-registered isomer identity and conversion study against tool-independent truth is under way ([protocol](benchmarks/2026-12-10-isomer-conversion-truth/PROTOCOL.md)).
- Browser and hardware: `@kent-tokyo/chematic-lite` (new in 1.3.5) is a small WASM build for pages that only need SMILES, SMARTS, fingerprints, descriptors and SVG, with the same results as the full package; SMARTS isotopes are checked by default in both WASM packages, as in RDKit. x86-64 artifacts now target x86-64-v2 (hardware POPCNT).

- Names and NMR (new in 1.3.14): English chemical names read into structures (unsupported or ambiguous names are errors), and offline 1H and 13C shift estimates with an uncertainty per signal.
- What each release added is in the [changelog](CHANGELOG.md), which links the older archives.

See [validation](docs/reference/validation.md), the [benchmark index](benchmarks/README.md) and the [open-work ledger](docs/reference/roadmap-open-work.md).

## Direction

chematic stays **RDKit-compatible by default**: default results follow a named RDKit release (currently 2026.09), and differences are recorded as defects or adjudicated divergences. Original methods are welcome but **additive and opt-in** (for example the basin first pick in 3D, and the RDKit 2027.03 preview profile selected with `RdkitRelease`). Each new capability is scoped before it is built: the need it serves, its maintenance cost and how it fits a cheminformatics library. Breadth for its own sake is not a goal.

## Priority order

1. **Release integrity:** run Rust, Python, WASM, compatibility, security and package gates on the exact tag; verify crates.io, npm, PyPI and GitHub artifacts independently.
2. **Correctness:** classify Cleanup, MCS, CTfile, stereo, reaction, SMARTS, R-group and interchange residuals. Keep typed refusals visible.
3. **Equivalent-work performance:** separate parsing, first use, prepared reuse, startup, memory and batch work. Use paired blocks and a second host for broad claims.
4. **Workflow and 3D quality:** assess graph and document semantics, 3D typing, geometry, energy, convergence, stereo, clashes, conformer quality, time and memory on unused inputs.

## Product phases

Regulatory support starts with the optional independent
[`chematic-regulatory`](crates/chematic-regulatory/README.md): versioned,
source-attributed offline JP 化管法 list screening is implemented (foundation
and first-source phases 1–2). The v2 registry adds official ISHL label/SDS,
PDSCL statutory/designation-order and CSCL class I/II specified lists with
effective intervals and edition history (phase 3). Independent
[`chematic-ghs`](crates/chematic-ghs/README.md) and
[`chematic-sds`](crates/chematic-sds/README.md) add explicit published-source
acquisition/normalization and structured SDS consistency checks (phases 4–5).
Exact mixture concentration/group/exemption rules include sourced JP PRTR/SDS
product rules (phase 6). Explicit caller-local EU/US/CN/KR source adapters and
source-identifier indexes complete phase 7 within the documented edition/scope
limits. See the [acceptance ledger](docs/reference/regulatory-followups.md) and
[international source guide](docs/reference/international-regulatory-sources.md).
List hits remain candidates for review; mixture conclusions are conditional on
reviewed rules/facts. SDS authoring/management applications (phase 8) remain
separate projects.

| Phase | Focus | State |
|---|---|---|
| P0 | Release integrity and evidence | Active |
| P1 | Parsing, reactions, SMARTS, descriptors, interchange | Maintenance |
| P2 | Fingerprints, search, stereo, identity | Active |
| P3 | 2D/3D, force fields, conformer quality | Active |
| P4 | Bindings, CLI, MCP, browser products | Active |
| P5 | Cross-platform publication and hardening | Active |
| P6 | Advanced chemistry breadth | Selective |
| P7 | Structural biology: macromolecular complexes (mmCIF) | Active |

## Accuracy packages

| Package | State |
|---|---|
| A0 Evaluation contract | Complete |
| A1 Perception and descriptors | Active |
| A2 Stereo and identity | Active |
| A3 Fingerprints and retrieval | Maintenance |
| A4 Workflows and interchange | Active |
| A5 Independent adjudication | External |
| A6 3D and force fields | Active |

## Structural biology plan

Goal: read a protein, nucleic-acid and ligand complex once, select the part that matters, analyse its surroundings and save it, within chematic alone.

| Phase | Scope | State |
|---|---|---|
| 1 | Reusable structure object and one selection API for Rust and Python: molecule kind (polymer, branched, ligand, water, metal), polymer type, chain, residue range, component, atom name, element, model, alternate location; union, intersection and difference | Done (1.3.5; [reference](docs/reference/mmcif-selection.md)) |
| 2 | Local environment extraction: atoms and residues within a distance, across biological-assembly copies, optional water and metals, with registered bonds, coordination and secondary structure attached | Done (1.3.5; [reference](docs/reference/mmcif-environment.md)) |
| 3 | Writing selections: mmCIF and PDB for the complex or part of it, SDF for CCD-based ligands, JSON for atoms, residues, contacts and annotations; information lost to a format or to the selection boundary is reported | Done (1.3.5; [mmCIF/PDB](docs/reference/mmcif-export.md), [SDF/JSON](docs/reference/mmcif-ligand-sdf-json.md)) |

Each phase closes only when results equal the existing APIs on the same input, an independent all-pairs distance check agrees, and written files read back (also by an independent parser) with the same coordinates and identifiers.

Solvent-accessible surface area of a selection (Shrake-Rupley, ProtOr radii, per atom and residue, polar/apolar) is released since 1.3.8; per-atom areas equal FreeSASA 2.2.1 on the same atoms and radii ([reference](docs/reference/mmcif-sasa.md)).

Next candidates, to be scoped one by one: crystal symmetry operations for macromolecular entries, modified amino acids and nucleotides, glycans and other branched entities, NMR multi-model statistics, backbone φ/ψ, BinaryCIF, confidence annotations of predicted structures. Out of scope: structure prediction, production molecular dynamics, crystallographic refinement, cryo-EM image processing and a full molecular viewer.

## Evidence rules

Record versions, hashes, corpus, options, host, failure policy and every refusal or skipped row. A source pass is not a package result; coverage is not chemistry accuracy. Once inspected, a sealed dataset becomes development data. See the [benchmark method](docs/reference/benchmark.md) and [compatibility scope](docs/reference/compatibility-scope.md).
