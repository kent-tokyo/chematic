# chematic roadmap

> Release line: **v1.3.4**. The checked Cleanup API reports ambiguous metal transformations.

chematic shares one Rust chemistry core across Rust, Python, Node and WASM. The priorities are correctness, explicit limits and reproducible evidence.

## Current position

- Selected SMILES/SMARTS, descriptor, fingerprint, search and MOL/SDF paths are stable. pKa/ADMET, IUPAC, broad Markush/polymer support and rich CDXML editing remain bounded or experimental.
- 3D (ETKDGv3, MMFF94, UFF) is active work with RDKit-compatible defaults: embedding, MMFF convergence and declared stereo match RDKit 2026.09.2 on the [3D-by-category record](benchmarks/2026-11-29-3d-categories-v128.md), and restraints, RMS pruning and core-constrained embedding follow RDKit's APIs. On pre-registered unseen PDB sets, chematic and RDKit 2026.09.3 with the same distance-dependent dielectric return the same ensembles ([holdout v4](benchmarks/2026-12-09-3d-pdb-holdout-v4/README.md)); against RDKit's default recipe chematic recovers more crystal poses at top-1, and the opt-in basin pick does not yet lead the same-recipe RDKit arm at top-5 ([holdout v5](benchmarks/2026-12-09-3d-pdb-holdout-v5/README.md)). Raw ETKDG coordinates are not bit-identical to RDKit for every molecule.
- 2D and reaction drawings passed a pre-registered holdout against RDKit and Indigo (fewer clashes and crossings on 5,997 PubChem molecules; consistent reactant/product layouts on 4,894 USPTO-50k reactions); narrow forks remain the one 2D measure where chematic trails ([record](benchmarks/2026-12-09-depiction-holdout/RESULTS.md)).
- MCS with RDKit FMCS options has zero mismatches on a pre-registered unseen set; McSplit was evaluated and not adopted. The earlier frozen v2 holdout is historical candidate evidence.
- Cross-format meaning preservation is checked by format-specific contracts. Unsupported or lossy conversions report refusal or explicit loss.
- New in 1.3.4 and experimental: `chematic-trajectory` (XTC/TRR/DCD and other trajectory I/O, RMSD/RMSF, periodic geometry, RDF) and `chematic-surface` (volumetric grids and isosurfaces). Formats and analyses have explicit limits; large-file reads were measured against MDAnalysis and mdtraj on one host; published WASM on Safari and physical devices is not yet verified.

See [validation](docs/reference/validation.md), the [benchmark index](benchmarks/README.md) and the [open-work ledger](docs/reference/roadmap-open-work.md).

## Priority order

1. **Release integrity:** run Rust, Python, WASM, compatibility, security and package gates on the exact tag; verify crates.io, npm, PyPI and GitHub artifacts independently.
2. **Correctness:** classify Cleanup, MCS, CTfile, stereo, reaction, SMARTS, R-group and interchange residuals. Keep typed refusals visible.
3. **Equivalent-work performance:** separate parsing, first use, prepared reuse, startup, memory and batch work. Use paired blocks and a second host for broad claims.
4. **Workflow and 3D quality:** assess graph and document semantics, 3D typing, geometry, energy, convergence, stereo, clashes, conformer quality, time and memory on unused inputs.

## Product phases

| Phase | Focus | State |
|---|---|---|
| P0 | Release integrity and evidence | Active |
| P1 | Parsing, reactions, SMARTS, descriptors, interchange | Maintenance |
| P2 | Fingerprints, search, stereo, identity | Active |
| P3 | 2D/3D, force fields, conformer quality | Active |
| P4 | Bindings, CLI, MCP, browser products | Active |
| P5 | Cross-platform publication and hardening | Active |
| P6 | Advanced chemistry breadth | Selective |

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

## Evidence rules

Record versions, hashes, corpus, options, host, failure policy and every refusal or skipped row. A source pass is not a package result; coverage is not chemistry accuracy. Once inspected, a sealed dataset becomes development data. See the [benchmark method](docs/reference/benchmark.md) and [compatibility scope](docs/reference/compatibility-scope.md).
