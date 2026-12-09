# chematic roadmap

> Release line: **v1.3.4**. The checked Cleanup API reports ambiguous metal transformations.

chematic shares one Rust chemistry core across Rust, Python, Node and WASM. The priorities are correctness, explicit limits and reproducible evidence.

## Current position

- Selected SMILES/SMARTS, descriptor, fingerprint, search and MOL/SDF paths are stable. pKa/ADMET, IUPAC, broad Markush/polymer support and rich CDXML editing remain bounded or experimental.
- 3D (ETKDGv3, MMFF94, UFF) is active work with RDKit-compatible defaults: on the [3D-by-category record](benchmarks/2026-11-29-3d-categories-v128.md) embedding, MMFF convergence and declared stereo match RDKit 2026.09.2, and restraints, RMS pruning and core-constrained embedding follow RDKit's APIs. On a pre-registered unseen PDB set with the same distance-dependent dielectric, chematic and RDKit 2026.09.3 return the same ensembles on 900/900 ligand-seed pairs ([holdout v4](benchmarks/2026-12-09-3d-pdb-holdout-v4/README.md)); this is parity, not a lead over RDKit. Raw ETKDG coordinates are not bit-identical to RDKit for every molecule.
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
