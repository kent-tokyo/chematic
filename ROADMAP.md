# chematic roadmap

> Release line: **v1.3.17**. Changes on `main` since then are listed under [Unreleased](CHANGELOG.md#unreleased) and go into the next release.

chematic shares one Rust chemistry core across Rust, Python, Node and WASM. Its aim is an engine whose correctness rests on proofs and independent checks: core algorithms have [machine-checked proofs](docs/reference/formal-verification.md) about reference models, and the Rust code is tested against them. The other priorities are explicit limits and reproducible evidence.

## Current position

- Selected SMILES/SMARTS, descriptor, fingerprint, search and MOL/SDF paths are stable. pKa/ADMET, IUPAC name generation, broad Markush/polymer support and rich CDXML editing remain bounded or experimental.
- 3D (ETKDGv3, MMFF94, UFF) follows RDKit's defaults, and restraints, RMS pruning and core-constrained embedding follow RDKit's APIs. Seeded ETKDGv3 and MMFF94 gave RDKit 2026.09.3's coordinates on 299 unseen PDB ligands on Linux and Windows, and the recommended ensemble recovers crystal poses as often as RDKit with the same recipe ([holdout v7](benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)); macOS arm64 matches on a [492-molecule development sample](benchmarks/2026-12-16-macos-arm64-3d-parity/README.md). The opt-in basin first pick passed [holdout v6](benchmarks/2026-12-10-3d-pdb-holdout-v6/README.md), but its gain is about 1 % and one seed of three is behind, so 3D is reported as RDKit parity.
- 2D and reaction drawings passed a pre-registered holdout against RDKit and Indigo (fewer clashes and crossings on 5,997 PubChem molecules; consistent reactant/product layouts on 4,894 USPTO-50k reactions); narrow forks remain the one 2D measure where chematic trails ([record](benchmarks/2026-12-09-depiction-holdout/RESULTS.md)).
- MCS with RDKit FMCS options has zero mismatches on a pre-registered unseen set; McSplit was evaluated and not adopted. RDKit-compatible BRICS and RECAP match RDKit 2026.09.3 on 4,991 NCI rows, including Kekulé-drawn input. The earlier frozen v2 holdout is historical candidate evidence.
- Identifiers: standard IUPAC InChI/InChIKey now also builds for WASM (same strings as native on 19,999 molecules). The pure-Rust InChI is marked non-standard (`InChI=1/`, key ending `NA`) from 1.3.5; see the [InChI migration note](docs/reference/inchi-migration.md). Canonical SMILES of molecules with many symmetric E/Z units no longer explodes in time (one ChEMBL dendrimer 9 min to 4 ms, identical output).
- Cross-format meaning preservation is checked by format-specific contracts. Unsupported or lossy conversions report refusal or explicit loss.
- Experimental since 1.3.4: `chematic-trajectory` (XTC/TRR/DCD and other trajectory I/O, RMSD/RMSF, periodic geometry, RDF) and `chematic-surface` (volumetric grids and isosurfaces). Trajectory files of any size can now be streamed or indexed from Rust, Python and WASM; 18 of 20 MDAnalysisTests real files read like MDAnalysis and mdtraj by default (two DCDs need their cell convention named, [record](benchmarks/2026-12-10-trajectory-real-files/README.md)). The published 1.3.4 WASM package matched Node in Safari on macOS; iOS and other devices are unverified.
- Structural biology (mmCIF): atoms, residues, chains, CCD ligands, registered sequences, biological assemblies, contacts, superposition/RMSD, disulfides, metal coordination, secondary structure and solvent-accessible surface area are implemented, with one selection API, local environments and selection output ([plan](#structural-biology-plan)).
- Crystals: `cif_molecules` builds complete, symmetry-distinct molecules from small-molecule crystal CIFs (dative metal bonds, disorder parts, polymeric components reported separately), also from CIFs that declare only their space group, using a 564-setting space-group table equal to gemmi's ([space groups](docs/reference/space-groups.md)). On the pre-registered COD unseen set v3 it met the RDKit validity target (99.3 % against ≥ 99 %) and missed the moiety target (78.4 % against ≥ 90 %; Open Babel 3.2.1 53.2 %), so it stays experimental ([result](benchmarks/2026-12-12-cif-molecules-cod-holdout-v3/RESULT.md)).
- Data checks: `chematic validate` for SDF files record by record (a CI workflow checks it on one million PubChem records against RDKit), `chematic convert --checked` for every format chematic reads back, `chematic diff` and `diff_molecules` for aspect-by-aspect comparison, and explanations of why a SMARTS query does not match. A pre-registered isomer identity and conversion study against tool-independent truth is under way ([protocol](benchmarks/2026-12-10-isomer-conversion-truth/PROTOCOL.md)).
- Browser and hardware: `@kent-tokyo/chematic-lite` is a small WASM build for pages that only need SMILES, SMARTS, fingerprints, descriptors and SVG, with the same results as the full package; SMARTS isotopes are checked by default in both WASM packages, as in RDKit. x86-64 artifacts now target x86-64-v2 (hardware POPCNT).
- Names and NMR: English chemical names read into structures (unsupported or ambiguous names are errors), an offline dictionary of trivial names, experimental IUPAC name writing, and offline 1H and 13C shift estimates with an uncertainty per signal.
- File formats: the conversion hub reads 116 and writes 104 formats in 1.3.17 ([format conversion](docs/reference/format-conversion.md)).
- What each release added is in the [changelog](CHANGELOG.md), which links the older archives.

See [validation](docs/reference/validation.md), the [benchmark index](benchmarks/README.md) and the [open-work ledger](docs/reference/roadmap-open-work.md).

## Direction

chematic is not meant to be a Rust copy of RDKit. Defaults are chosen in this order:

1. **Where a specification gives one right answer, that answer is the default**, even if RDKit differs (R/S and E/Z labels, SMARTS semantics, ring sets, MCS optimality). RDKit's reading stays available under its own name, such as `find_matches_rdkit_parity`.
2. **Where the value is a matter of definition, the default follows a named RDKit release**, currently 2026.09 (aromaticity, descriptors, standardization, 3D settings).
3. **Established native results keep their values**, such as `ecfp4()`, because changing them would break stored data.

Existing defaults that do not yet follow rule 1 are changed one at a time, each announced as a breaking change. New proofs go to algorithms where a wrong result would be silent, such as search pruning, canonicalization and graph edits.

Other differences from RDKit are recorded as defects or adjudicated divergences. Original methods are welcome but **additive and opt-in** (for example the basin first pick in 3D, and the RDKit 2027.03 preview profile selected with `RdkitRelease`). Each new capability is scoped before it is built: the need it serves, its maintenance cost and how it fits a cheminformatics library. Breadth for its own sake is not a goal.

## Priority order

1. **Release integrity:** run Rust, Python, WASM, compatibility, security and package gates on the exact tag; verify crates.io, npm, PyPI and GitHub artifacts independently.
2. **Correctness:** classify Cleanup, MCS, CTfile, stereo, reaction, SMARTS, R-group and interchange residuals. Keep typed refusals visible.
3. **Equivalent-work performance:** separate parsing, first use, prepared reuse, startup, memory and batch work. Use paired blocks and a second host for broad claims.
4. **Workflow and 3D quality:** assess graph and document semantics, 3D typing, geometry, energy, convergence, stereo, clashes, conformer quality, time and memory on unused inputs.

## Product phases

Regulatory, GHS and SDS support is developed in
[Chemilva](https://github.com/kent-tokyo/chemilva). The `chematic-regulatory`, `-ghs` and `-sds` crates re-export
its published crates.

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

Next candidates, to be scoped one by one: crystal symmetry operations for macromolecular entries, modified amino acids and nucleotides, glycans and other branched entities, NMR multi-model statistics, backbone φ/ψ, confidence annotations of predicted structures, and BinaryCIF in the structure API (the conversion hub reads it since 1.3.16). Out of scope: structure prediction, production molecular dynamics, crystallographic refinement, cryo-EM image processing and a full molecular viewer.

## Evidence rules

Record versions, hashes, corpus, options, host, failure policy and every refusal or skipped row. A source pass is not a package result; coverage is not chemistry accuracy. Once inspected, a sealed dataset becomes development data. See the [benchmark method](docs/reference/benchmark.md) and [compatibility scope](docs/reference/compatibility-scope.md).
