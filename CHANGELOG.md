# Changelog

This file summarizes user-visible changes. Exact validation and performance claims belong to dated records tied to the artifact, corpus, comparator, options and host.

Older notes are preserved in the [v1.2.0–v1.2.9 archive](docs/archive/changelog-v1.2.0-through-v1.2.9.md), [v1.0.42–v1.1.9 archive](docs/archive/changelog-v1.0.42-through-v1.1.9.md) and [earlier archive](docs/archive/changelog-through-v1.0.41.md). Tagged releases and [GitHub Releases](https://github.com/kent-tokyo/chematic/releases) retain publication history.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and public releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Performance

- `sa_score` no longer builds the full ring descriptor bundle (rotatable
  bonds, HBA, aromatic rings, ring families) for the three ring values it
  reads; about 1.6x faster per molecule, scores bit-identical. This undoes
  the slowdown introduced in 1.0.38.
- Augmented ring set (used by aromaticity perception, aromatic ring counts,
  ring descriptors and ETKDG ring classification): candidate XOR rings that
  repeat a known ring or are not one simple cycle are rejected before the
  cycle is rebuilt; about 3x faster, identical rings on 48.8k molecules.
- Python `MoleculeBatch.from_smiles` and `MoleculeBatch.rdkit_ecfp_config`
  run in parallel (rayon; `RAYON_NUM_THREADS` caps the threads). Output
  order and the first-failure error are unchanged.

### Added

- `scripts/benchmarks/bench_toolkit_landscape.py` and the
  `toolkit-landscape.yml` workflow: chematic, RDKit, Open Babel, Indigo, CDK
  and FPSim2 on one runner and one ChEMBL 36 sample (parse, canonical
  SMILES, InChI, ECFP4, descriptors, substructure, SDF read/write,
  standardization, MCS, similarity, 4-thread batch APIs).
- RDKit-compatible BRICS and RECAP (`chematic_rxn::fragmentation`): ports of
  `BRICS.FindBRICSBonds`, `BreakBRICSBonds`, `BRICSDecompose`
  (`minFragmentSize`, `keepNonLeafNodes`, `singlePass`, `onlyUseReactions`,
  `returnMols`) and `Recap.RecapDecompose` with its parent/child hierarchy
  (`GetLeaves`, `GetAllChildren`, `getUltimateParents`). Fragment SMILES carry
  RDKit's `[n*]` labels; stereocentres keep their configuration when bonds
  are cut. Python: `brics_decompose`, `find_brics_bonds`, `break_brics_bonds`,
  `recap_decompose`, `RecapHierarchyNode`; WASM: `brics_decompose_json`,
  `find_brics_bonds_json`, `break_brics_bonds`, `recap_decompose_json`.
  The older `brics_fragments` / RECAP helpers are unchanged.
- QED components: `qed_properties`, `qed_desirabilities`, `qed_weighted`,
  `qed_from_properties` and the `QED_WEIGHT_MEAN/MAX/NONE` weights (Python:
  `qed_properties`, `qed_desirabilities`, `qed_score(weights=..., properties=...)`,
  `QEDproperties`; WASM: `qed_properties`, `qed_desirabilities`, `qed_weighted`).
- RDKit graph queries: `rdkit_subgraphs_of_length` /
  `rdkit_unique_subgraphs_of_length` (`FindAllSubgraphsOfLengthN`,
  `FindUniqueSubgraphsOfLengthN`, same order and discriminators) and
  `rdkit_canonical_rank_atoms` (`CanonicalRankAtoms` with `breakTies`,
  `includeChirality`, `includeIsotopes`; `break_ties=False` gives symmetry
  classes). Python `Mol` methods of the same names; WASM
  `rdkit_subgraphs_of_length_json`, `rdkit_canonical_rank_atoms`.
- PAINS family selection: `PainsFamily`, `pains_family`,
  `pains_matches_detailed_in` (RDKit FilterCatalog `PAINS_A`/`B`/`C`);
  Python `Mol.pains_alerts_detailed(families=["A", ...])`; WASM
  `pains_matches_in_families_json`.
- Exact Ipc: `ipc_exact_coefficients` (integer characteristic polynomial)
  and `ipc_exact` (`(Ipc, AvgIpc)` without eigenvalue rounding); Python
  functions of the same names.
- Reaction drawings: agents (`reactants>agents>products`) drawn smaller above
  the arrow, which grows to fit them; optional atom-map numbers,
  per-reactant colors (RDKit's `highlightByReactant`) and a reaction-centre
  highlight (bonds broken, formed or changed, from the atom maps). With atom
  maps each product's kept atoms are drawn where its main reactant has them
  (template layout; a product with wedges is redrawn on the new coordinates
  only when no wedge is lost, otherwise turned as a whole), never with more
  clashes or crossings than its own drawing. Rust
  `ReactionDrawOptions`, `depict_reaction_svg_with`, `reaction_layouts`;
  Python `reaction_svg(..., show_agents=, show_atom_maps=,
  highlight_by_reactant=, reactant_colors=, highlight_reaction_center=,
  reaction_center_color=, align_products=, dark=, kekulize=, background=)`
  and `reaction_coords`; WASM `depict_reaction_svg_with_options`.
- Template-matched 2D layout (RDKit's `GenerateDepictionMatching2DStructure`):
  Rust `compute_layout_with_template`, Python `Mol.depict_data_matching`.
- `scripts/benchmarks/reaction_depiction_quality.py`: reaction depiction
  consistency and product drawing quality against RDKit and Indigo.
- `compact_conformer_ensemble(first="basin")` (Rust
  `compact_conformer_ensemble_with_selection` with `CompactFirst::BASIN`):
  the first conformer is the candidate with the largest Boltzmann-weighted
  neighbourhood (kT 1 kcal/mol, 1 Å) instead of the lowest-energy one. See
  `benchmarks/2026-12-09-3d-top1-basin/`.

- `chematic_smiles::rdkit::rdkit_num_atoms_approx_rings`: the RDKit atom
  count also for Kekulé inputs whose ring system makes RDKit fall back to its
  approximate ring finder (the 3 PubChem bis-strapped porphyrins that
  `rdkit_num_atoms` refused). Python `Mol.rdkit_num_atoms()` uses it; aromatic
  inputs on such ring systems still raise.

### Changed

- QED now reduces like RDKit 2026.09's C++ `calcQED` (plain sums, no 1e-10
  floor), so scores equal RDKit 2026.09.3 bit for bit; earlier releases
  followed the Python `sum()` of RDKit 2026.03 and could differ in the last
  digit.
- `depict_reaction_svg` / `reaction_svg` now draw a reaction's agents.
- 2D layout: at a chain fork where one branch goes on and the other ends
  (an OH on a polyol carbon) the branch going on keeps the zigzag, so the
  chain no longer curls round into a ring shape; branch points left as
  narrow forks (two bonds under 90° apart) are widened where that adds no
  clash or crossing. On the rdkit-js 10k corpus, rows with a narrow fork
  148 → 34 (RDKit 2026.09.3: 2, Indigo 1.49.0: 2); rows with a clash 3 → 3,
  with a crossing 115 → 116. Some stereocentres are now drawn with a hash
  where they had a wedge (same configuration).
- Python `Mol.minimize_mmff94` now runs the RDKit-compatible MMFF94
  optimizer (same result as RDKit `MMFFOptimizeMolecule`, 200 iterations)
  when MMFF94 types every atom, instead of the older numeric-gradient
  minimizer, which remains the fallback. About 1.5x RDKit's speed instead of
  0.09x on drug-like molecules.

## [1.3.4] - 2026-12-09

### Added

- Python 3.14 wheels (CPython 3.14 on Linux x86-64/aarch64, macOS
  x86-64/arm64 and Windows), the `Programming Language :: Python :: 3.14`
  classifier and a CI job that runs the pytest suite on a 3.14 wheel.
- OpenSSF Scorecard workflow (`scorecard.yml`) with results published to
  scorecard.dev and a README badge.
- New crate `chematic-trajectory`: streaming trajectory analysis on a common
  frame (positions and cell in Å). Bounded readers for GROMACS XTC
  (compressed, magic 1995) and TRR, CHARMM/NAMD DCD, GRO, DL-POLY HISTORY,
  XYZ / Extended XYZ and LAMMPS dump; bounded XTC, TRR and DCD writers with
  seekable frame indices; per-frame XTC precision and DCD control headers.
  Analysis: RMSD with a proper rotation, RMSF, weighted rigid alignment and
  trajectory mean, fixed-cell unwrapping, periodic minimum image (bounded
  search for skewed cells, fast path for diagonal cells), periodic angles,
  torsions and bonded reconstruction, periodic contacts and nearest targets,
  streaming distance / angle distributions and periodic radial distribution
  functions. Python: `TrajectoryRmsf`, `trajectory_aligned_rmsd`,
  `TrajectoryRdf`, `periodic_spatial_contacts`, `periodic_spatial_nearest`;
  WASM: streaming RMSF / aligned RMSD. CLI `chematic trajectory-xtc-to-extxyz`
  streams XTC to Extended XYZ (XTC precision and explicit periodicity kept in
  the metadata). Limits and refusals are listed in the crate README.
- New crate `chematic-surface`: Cartesian sampling of volumetric grids
  (including skewed grids), marching-cubes isosurfaces (classic table, with
  an explicit tetrahedral alternative for ambiguous cells), mesh normals,
  area and closed signed volume, and OBJ / ASCII PLY export. Grid readers in
  `chematic-mol`: bounded MRC/CCP4 maps, DelPhi binary PHI maps and XSF /
  AXSF data grids. Python: `VolumetricGrid` (`from_cube`, `from_xsf`,
  `from_mrc`, `from_delphi_phi`, `interpolate`, `interpolate_many`,
  `isosurface`), `SurfaceMesh`, `surface_mesh_metrics`; WASM:
  `cube_isosurface_json`, `cube_tetrahedral_isosurface_json`,
  `cube_sample_points_json`, `surface_mesh_metrics_json`, `xsf_grid_json`,
  `mrc_grid_json`, `delphi_phi_grid_json`. Isosurfaces converge on analytic
  quadrics; no general topology guarantee is made.
- Playground: Cube isosurface preview, signed surfaces, slices and mesh
  export.
- Spatial queries (Python; Rust `chematic_3d`): bounded non-periodic radius graphs
  (`radius_graph`), atom-set selection within a distance and nearest-atom
  queries (`spatial_contacts`, `select_within`, `nearest_atoms`), aromatic
  ring geometry and ring stacking classification
  (`aromatic_ring_geometries`, `ring_stacking_geometry`).
- Versioned molecular graph feature batches for ML (`molecular_graph_batch`,
  Rust `chematic_fp::graph_features`).
- Deterministic scaffold-based dataset split (`scaffold_split`, Rust
  `chematic_chem::scaffold_split`); selected scaffold heteroatoms no longer
  gain spurious hydrogens.
- CLI `chematic normalize`: streams a CSV or TSV table and appends molecular
  normalization results.
- Python and WASM builds from source take the surface and trajectory
  bindings as opt-in Cargo features (`surface`, `trajectory`); the published
  wheels and npm package include both.
- Ligand-preparation diff against RDKit: `scripts/validation/ligand_prep_rdkit_diff.py`
  compares parse, `AddHs` atom order, `EmbedMolecule(randomSeed)` coordinates,
  stereo perceived from those coordinates, and Gasteiger charges (hydrogens
  included) with RDKit on any SMILES list, through the Python wheel or the
  Rust crates (`chematic-3d` example `ligand_prep_dump`), and exits non-zero on
  a difference so a pipeline can gate on it. Guide:
  `docs/use-cases/docking-ligand-prep.md`.
- `XtcIndex::scan` (Rust) builds an XTC seek index from frame headers and
  compressed lengths without decoding coordinates: 0.045 s instead of 1.18 s
  for a 105 MB, 50,000-atom file. Headers, padding, truncation and limits are
  still checked; packed coordinates are validated when a frame is read.
  `XtcIndex::build` keeps full up-front validation. Large-file cold/warm read
  measurements against MDAnalysis and mdtraj are in
  `validation/results/trajectory-scale-2026-12-09/`.
- Whole-file XTC / TRR / DCD reading and writing in Python
  (`read_trajectory`, `write_trajectory`), WASM (`read_trajectory_json`,
  `write_trajectory`) and the CLI (`chematic trajectory-convert`, to and from
  frame JSON), on `chematic_trajectory::bytes_io`. Frames carry positions and
  cell (Å), velocities (Å/ps), forces (kJ/(mol Å)), step and time; data a
  format cannot store is refused. Workflow `distributed-artifact-parity.yml`
  checks that the wheel, CLI and WASM read the MDAnalysis fixtures alike and
  write identical files.
- MMFF94 distance-dependent dielectric (RDKit `SetMMFFDielectricModel(2)`):
  `RdkitMmffField::set_distance_dependent_dielectric`, matching RDKit
  2026.09.3 energy, gradient and minimization. `compact_conformer_ensemble`
  takes it as `dielectric="distance"` (Python; ε defaults to 4) and
  `compact_conformer_ensemble_with_dielectric` (Rust): candidates are
  minimized and ranked with ε = 4r, which on recently released PDB ligands
  put the first and first five conformers closer to crystal poses than the
  constant dielectric. See `benchmarks/2026-12-09-3d-pose-dielectric/`.
- `rdkit_avalon_fp_with_rand` / `AvalonRand` (Rust) and `rand=` on
  `Mol.rdkit_avalon_fp` / `rdkit_avalon_fp_numpy` (Python): the Avalon
  toolkit breaks ring-perception ties with the C library's `rand()`, so
  RDKit's Avalon bits differ between its Linux, macOS and Windows builds
  for a few fullerene adducts. Choose `"glibc"`, `"apple"` or `"msvc"`.
- CLI `chematic convert --output-format mol2 --checked`: the checked MOL2
  conversion JSON (same result as Python `convert_to_mol2_checked` and WASM
  `convert_to_mol2_checked_json`); workflow `distributed-artifact-parity.yml`
  compares the three artifacts.
- `bench_rdkit_tfd.py --tolerance` records bit-identical and within-tolerance
  counts and the largest absolute difference.
- RDKit-compatible Gaussian shape alignment: `rdkit_shape_align` and
  `rdkit_shape_score` (Python module functions; Rust
  `chematic_3d::rdkit_shape_align` / `rdkit_shape_score`), ports of RDKit
  2026.09.3 `rdShapeAlign.AlignMol` / `ScoreMol` (PubChem shape with
  Gobbi-Poppinger colour features). Scores and aligned coordinates are equal
  to RDKit on 1,188 development alignments and on both pre-registered
  held-out sets (997 and 300 pairs, 4 alignment and 2 score settings);
  record `benchmarks/2026-12-08-rdkit-shape-align/`.
- RDKit-compatible torsion fingerprint deviation (TFD): `Mol.rdkit_tfd`,
  `rdkit_tfd_matrix`, `rdkit_torsion_lists` and `rdkit_torsion_weights`
  (Rust `chematic_3d::rdkit_tfd*`), ports of RDKit 2026.09.3
  `TorsionFingerprints`. Equal to RDKit on every molecule and setting of the
  development set and both pre-registered held-out sets; record
  `benchmarks/2026-12-08-rdkit-tfd/`.
- RDKit-compatible grid shape scores: `rdkit_shape_tanimoto_dist`,
  `rdkit_shape_protrude_dist` and `rdkit_shape_tversky_index` (Python
  module functions; Rust `chematic_3d::rdkit_shape_*` with
  `RdkitShapeGridOptions`), ported from RDKit 2026.09.3 `rdShapeHelpers`.
  Bit-identical to RDKit on 297 development pairs and two pre-registered
  held-out sets (300 PDB ligand pairs, 993 embedded pairs), 7 settings each;
  record `benchmarks/2026-12-08-rdkit-shape-similarity/`.
- RDKit-compatible Dragon-style 3D descriptor vectors: `rdkit_autocorr3d`
  (80), `rdkit_rdf` (210), `rdkit_morse` (224), `rdkit_whim` (114),
  `rdkit_getaway` (273) and `rdkit_coulomb_matrix`, ported from RDKit
  2026.09.3 `rdMolDescriptors` (`CalcAUTOCORR3D` … `CalcCoulombMat`), with
  per-atom `weights` in place of RDKit's `CustomAtomProperty` (Rust
  `chematic_3d::rdkit_*`, Python `Mol.rdkit_*(coords)`). The older
  `whim`/`getaway`/`rdf_descriptors`/`autocorr_3d` keep their own shorter
  definitions. Every value matched RDKit on 297 development molecules and on
  two pre-registered held-out sets (300 PDB ligands, 993 embedded molecules);
  record `benchmarks/2026-12-08-rdkit-3d-descriptors/`.
- Checked MOL2 conversion for any input format (Rust
  `hub_convert_to_mol2_checked`, Python `convert_to_mol2_checked`, WASM
  `convert_to_mol2_checked_json`): each record keeps the ordinary MOL2 when it
  reads back to the source identity, else uses a screened 3D MOL2, else a
  checked V2000 MOL, and reports the format, method and reason, plus whether
  the ordinary MOL2 would have lost identity (for example stereo). Ordinary
  `convert` output is unchanged.
- Lean 4 proofs for the MCS reachability bound and threshold MCS results
  (`formal/graph`), checked against the Rust implementation; MCS is also
  checked against exhaustive four-vertex graphs.

### Changed

- The PyPI description (`crates/chematic-py/README.md`) now matches the
  current API: `RWMol` editing, `useFeatures=True` and RDKit-compatible
  Morgan / FCFP methods are listed; `rdkit_compat` Morgan keeps chematic's
  native bit positions.
- `rdkit_avalon_fp` (and Python `rdkit_avalon_fp`) now follows the C
  library of the platform it is compiled for, like an RDKit build for that
  platform: macOS and Windows results change for those few molecules
  (Linux and WASM are unchanged, glibc).
- MCS of three or more inputs searches connected subgraphs of the input
  with the fewest bonds and tests containment in the others (RDKit's
  approach) instead of mapping every input at once, unless
  `match_chiral_tag`, `complete_rings_only`, ring fusion or a seed is set.
  With the default node limit, unseen calls without options went from 215
  to 251 of 252 completed (RDKit 251); see
  `benchmarks/2026-12-08-mcs-default-limit/`.
- Python `PreparedFingerprintIndex.from_smiles` now builds the population-sorted
  layout by default (`population_sorted=True`). Results (ids, scores, tie
  order) are unchanged; pass `population_sorted=False` for the previous
  layout. See `benchmarks/2026-12-08-similarity-near-threshold/`.

### Fixed

- An unbracketed SMILES over the 100,000-atom parser cap is now refused as
  `SmilesError::ResourceLimit { resource: "atoms", .. }` instead of an
  "invalid bracket atom" error.
- The Python `gasteiger_charges` and `to_pdbqt` docs described heavy-atom-only
  input and named a non-existent `chematic_ff.gasteiger_charges()`; they now
  show the explicit-hydrogen docking path (polar hydrogens written as `HD`).
- DCD writing (Rust `write_frames`, Python `write_trajectory`, WASM
  `write_trajectory`, CLI `trajectory-convert`) now refuses cells that are not
  in the standard orientation (a along +x, b in the xy plane) instead of
  silently rotating the cell, which changed periodic distances; use XTC or
  TRR for such cells.
- Reactions, `run_smirks_checked(..., rdkit_compat=True)`: products now
  match RDKit 2026.09.3 `RunReactants` on all 308,380 applications of the
  USPTO-50k train templates (retro on own and other products, forward on own
  reactants; `benchmarks/2026-12-08-uspto-template-rdkit-parity/`). Fixed: a
  product-template `[C@@;H0;...]` read as having an implicit H (inverted
  centre); a product template's `/` `\` losing to markers carried from the
  reactant (E/Z flip); reactant-template `/` `\` now ignored when matching,
  as RDKit does, instead of a typed refusal (also in `ReactionTemplateSet`
  with the RDKit profile); ring-closure order on two-closure stereocentres
  read from the SMILES ring numbers instead of a refusal; an E/Z lost when
  the marker was shared with a reset N=N.
- RDKit-compatible aromaticity: a non-aromatic ring with at least three
  non-carbon atoms is now checked as a candidate cycle even when a multiple
  bond elsewhere in the molecule rules out the all-single shortcut (PubChem
  oxadiaziridines such as `CC(=O)OC(C)(C)N1N(C)O1`), and a bracket `[Si]`
  below valence four (an RDKit radical) goes through the RDKit model, so
  `C1=CC=C[Si]1` is no longer aromatic. Morgan fingerprints now match RDKit
  2026.09.3 on these PubChem molecules; scan of the 10,000,949-row PubChem
  prefix in `scripts/validation/pubchem_prefix_rdkit_rescan.py`.

## [1.3.3] - 2026-12-08

### Added

- Fingerprint search: an opt-in population-sorted prepared index (Rust
  `PreparedFingerprintIndex::into_population_sorted` /
  `PopulationSortedFingerprintIndex`, Python `population_sorted=True`). It
  scans only the bit-population groups that can reach the Tanimoto cutoff and
  keeps original ids, scores and tie order; the default index is unchanged.
  See `docs/reference/prepared-fingerprint-search.md`.
- RDKit-compatible fingerprints and standardization, each compared with RDKit
  2026.09.3 molecule by molecule: FCFP (`rdkit_fcfp`, Morgan with RDKit's
  feature invariants), ErG (`rdkit_erg`, 315 values), and the
  `rdMolStandardize` functions composed as RDKit composes them
  (`rdkit_fragment_parent`, `rdkit_charge_parent`, `rdkit_isotope_parent`,
  `rdkit_stereo_parent`, `rdkit_tautomer_parent`, `rdkit_super_parent`,
  `rdkit_largest_fragment`, `rdkit_uncharge`; Rust in `chematic-fp` and
  `chematic-chem`). On the rdkit-js 10k corpus, 21 lanes (10
  standardization, 10 fingerprints, 217 descriptors) have no unexplained
  difference; the remaining metal complexes are cases where RDKit's own
  result changes with atom order, is not stable on re-reading or gains
  hydrogens. Harness `scripts/validation/standardize_fingerprint_rdkit_parity.py`;
  record and pre-registered unseen sets in
  `benchmarks/2026-12-08-standardize-fingerprint-rdkit-parity`.

### Changed

- Faster prepared fingerprint searches with identical ordered results:
  cutoff 1.0 skips candidates with a different bit population and stops
  after `k` hits in the sorted index; top-k searches with k <= 16 over at
  least 4,096 entries keep a bounded heap instead of ranking every score;
  highly selective cutoffs use bit-population buckets; sorted-index searches
  avoid a division per rejected candidate.
- Repeated substructure searches with the same query molecule reuse its
  cached query graph (about 1.1-1.3x on three 1,000-row corpora).
- `SmartsSet.get_matches_many` / `get_matches_smiles` with `n_threads=0` or
  `1` run serially instead of creating a thread pool (about 2x for size-1
  batches).

### Fixed

- MCS with RDKit FMCS options now finishes every comparison RDKit 2026.09.3
  finishes within 10 s, with zero mismatches on a pre-registered unseen set
  (2,412 comparisons). `seed_smarts` grows from the seed's placements as RDKit
  does, and ring-only / ring-fusion checks prune earlier. A tied result's
  SMARTS may now be spelled from the other input. Record:
  `benchmarks/2026-12-08-mcs-rdkit-options-v2/`.
- RDKit-compatible aromaticity: all-single heteroatom cycles such as
  `S1SSSS1` and phosphorus cages are no longer skipped, and exocyclic donor
  partners are ordered by outer-shell electrons as in RDKit 2026.09.3
  (Se/Te/P cases). Morgan fingerprint differences against RDKit on the first
  500,000 PubChem CIDs fell from 41 (each fix alone: 20 and 22).
- Cleanup keeps a hydrogen atom that alone defines a double bond's E/Z
  (`[H]/N=C(\N)...`), as RDKit does; it removed the hydrogen and the E/Z
  with it. The RDKit descriptor list now counts such hydrogens in
  `NHOHCount`, and `NumBridgeheadAtoms` uses RDKit's stored rings (one
  chlorinated cage counted 2 instead of 4).
- Cleanup/normalize: a Kekulé-written aromatic cation (for example a
  phenazinium) was rewritten by the 1,5-conjugated iminium rule into an
  exocyclic iminium; RDKit matches that rule on its aromatic form and leaves
  it unchanged, as chematic now does.
- Format hub: rewriting a drawing read from a file (CDX -> CDXML, CDXML ->
  CDXML/MOL, MOL -> CDXML) kept its coordinates but lost stereo. A nitrogen
  stereocentre read from a drawing (lone pair stored as a fourth neighbour)
  got no wedge, so bridgehead amines lost their configuration (CDX -> CDXML
  0/4 in 1.3.2, now 4/4 read back by RDKit 2026.09.3); double bonds without
  declared E/Z were not drawn "either", so readers took a configuration from
  the drawing; and a neighbouring centre's wedge could be read as a double
  bond's E/Z marker. Also fixed from unseen-set failures: a centre at the
  wide end of a neighbour's wedge, bonds drawn exactly opposite after
  round-off, and undeclared double bonds whose substituents differ only by
  stereo. rdkit-js 10k stereo molecules, six conversion paths read back by
  RDKit: 30 mismatches in 1.3.2, 0 now; pre-registered unseen PDB set
  (2024H2, 710 molecules): 13 in 1.3.2, 0 now (two earlier unseen sets
  failed and are recorded in
  `benchmarks/2026-12-08-drawing-format-stereo-holdout`).
- Python `convert` accepts a ChemDraw CDX file as raw `bytes` with
  `input_format="cdx"` (it only accepted base64 text).

## [1.3.2] - 2026-12-07

### Validation

- Stereochemistry vs RDKit 2026.09.3 on unseen PDB components (pre-registered
  protocols, sets fetched at run time). Holdout v2 (1,123 components released
  before 2026): every default lane (accurate CIP, chiral centres, canonical
  SMILES stereo, stereoisomer count, CXSMILES enhanced stereo) had zero
  differing molecules, but the condition as registered was not met: the
  deprecated `cip_legacy` lane differed on 72 of 582 components, and 3
  `isomers` rows differed only because RDKit's enumerator emitted a
  non-canonical spelling. `cip_legacy` was then deprecated (see Deprecated)
  and excluded from the condition before a second set was fetched. Holdout
  v3 (1,201 components released 2026-01 to 2026-05): zero differing molecules
  in every default lane, including `isomers`; the excluded `cip_legacy` lane
  still differs (42 of 557). One RDKit version, one platform.
- MCS options vs RDKit 2026.09.3 `rdFMCS`: on the pre-registered unseen set
  (rows 3000-4999 of the 10k corpus, 1,608 comparisons) 1,522 match, 0
  mismatch, and 86 are not settled (45 where RDKit or both hit the 10 s
  limit, 41 where chematic stopped at its 1M search-node limit, several of
  them `seed_smarts` runs where chematic is slower than RDKit). Earlier
  held-out sets found 5 mismatches that were fixed before this run.
- Multi-axis CIP reproduction set: 91 of 91 labels equal to RDKit 2026.09.3.

### Added

- MCS: the RDKit FMCS options `threshold` (fraction of inputs that must
  contain the MCS), `match_valences`, `ring_compare` (permissive or strict
  ring-fusion checks) and `seed_smarts` (a fragment the MCS must contain), on
  Rust `find_mcs_with_options_checked` / `McsRdkitOptions`, the Python
  `find_mcs*` functions and the WASM `mcs_*_json_with_config` configs.
- Checked 3D MOL2 from SMILES: Rust, Python and WASM
  `smiles_to_mol2_3d_checked` embeds one conformer, writes MOL2 and refuses
  the output when chematic's RDKit-compatible MOL2 reader does not read back
  the input's canonical identity; `smiles_to_mol2_or_mol_checked` falls back
  to MOL. On 400 exposed (not held-out) molecules it returned 246 MOL2
  outputs, all read back to the input by RDKit 2026.09.3, and refused 154.
- MOL2 conversion report (`convert_to_mol2_with_report`, Rust/Python/WASM):
  lists isotopes, atom maps, stereo that relies on coordinates, atropisomers,
  enhanced groups and bond types (dative, quadruple, zero, query) that the
  MOL2 writer cannot encode, without changing the MOL2 text.
- MOL2 reader: opt-in RDKit 2026.09.3 formal-charge fallback when
  `UNITY_ATOM_ATTR` gives no numeric charge (the 2026.03-style default is
  unchanged).
- CXSMILES: reads RDKit's `w:atom.bond` wavy-bond declarations (and the
  legacy bond-only form) as explicitly unspecified double-bond or
  tetrahedral stereo.

### Deprecated

- Python `Mol.cip_stereo(mode="legacy")` now emits a `DeprecationWarning`.
  The labels are unchanged; the legacy engine disagrees with RDKit's
  `rdCIPLabeler` on ring centres (72 of 582 recent PDB components) and is kept
  only to reproduce old output. Use the default `mode="accurate"`.

### Fixed

- Depict: bicyclo[1.1.1]pentane, twistane, diamantane and the artemisinin
  ring skeleton are drawn from fixed templates, so they no longer come out
  with a crossing or with bonds up to 90% off the median length.
- Depict: atom pairs between 0.45 and 0.51 bond lengths apart are now counted
  as clashes and relieved; vancomycin and ginkgolide B no longer keep two
  atoms drawn almost on top of each other.
- Accurate CIP: an atropisomer axis met inside another stereo element's
  digraph now counts as an auxiliary descriptor (Rules 4 and 5 read `M` as
  `R` and `P` as `S`, as RDKit's `CIPLabeler` does), so two axes that only
  differ by each other's sense get `p`/`m`. All-carbon conjugated rings no
  longer use MANCUDE fractional atomic numbers (RDKit seeds them only with a
  heteroatom or charged atom), which fixes tropone axes. Multiple-axis
  reproduction set: 91/91 labels equal to RDKit 2026.09.3 (was 77/91).
- CDXML/CDX output: a stereo bridgehead nitrogen read from SMILES kept the
  wrong configuration through the conversion hub, and `write_cdxml` without
  coordinates (Python `to_cdxml()` default, CLI) put every atom at the origin
  and lost tetrahedral stereo; it now lays the molecule out.
- Stereo: a double bond explicitly marked unspecified is no longer given E/Z
  from neighbouring bond directions in CIP labels, CIP Rule 3 or SMILES
  output.
- CXSMILES: radical lists with several atoms (`|^1:0,2|`) kept only the first
  atom; atom labels, properties and radicals are written on the right atoms
  after a graph edit.
- Compact conformer ensembles: UFF is set up for each candidate instead of
  reusing the first candidate's field (five-coordinate phosphorus could get
  different coordinates and energies), and RMS pruning stops once the
  requested number of conformers is reached (same output, less work).

### Security

- `serde_json` updated to 1.0.157 (RUSTSEC-2026-0649, RUSTSEC-2026-0650).

## [1.3.1] - 2026-12-06

### Added

- Conversion hub: output-only formats `zin` (ZINDO input), `k` (InChI of
  each structure compared with the first, naming the first differing layer),
  `pointcloud` (van der Waals surface points), `stl` (binary STL of the atom
  spheres), `paint` (painter commands of the 2D depiction) and `png` (binary
  PNG depiction); `stl` and `png` are binary through the bytes API and CLI.
  Against Open Babel 3.1: `zin` identical for 117 of 120 drug-like molecules
  (the 3 others contain iodine, for which Open Babel counts no valence
  electrons); `k` identical on 400 molecules and on 11 pairs that differ in
  each InChI layer. chematic's ZINDO decks keep the structure's
  multiplicity (Open Babel always writes 1), its STL facets have outward
  normals (Open Babel's are zero) and its point clouds are reproducible.
- Conversion hub: `rinchi` (Reaction InChI 1.00, write; needs
  `native-inchi`) and `pov` (a POV-Ray 3.7 ball-and-stick scene that needs
  no include file). RInChI is identical to Open Babel 3.1 for all 5,007
  USPTO-50k reactions tested; the POV-Ray scene keeps the structure's
  handedness in POV-Ray's left-handed axes.

### Fixed

- MOL/SDF and CDXML output: a stereo trivalent nitrogen read from SMILES
  with one ring-closure bond (a bridgehead amine such as
  `C[N@@]4CC[C@@H]3C4`) was drawn with the wedge for the other
  configuration, so RDKit and chematic read the file back as the other
  stereoisomer. 1.3.0 regression from the bridgehead-nitrogen SMILES fix;
  found by the published-wheel gate (1 of 1,687 stereo rows of the exposed
  10k corpus).

## [1.3.0] - 2026-12-06

### Added

- Standard InChI as RDKit gives it from SMILES: opt-in Rust and Python
  profiles that first apply RDKit's hydrogen removal
  (`standard_inchi_rdkit_hydrogen_model`) or its full SMILES sanitization
  (`standard_inchi_rdkit_smiles_model`), with matching InChIKey methods.
  The graph-preserving `standard_inchi` is unchanged. On the 4,072-input
  stress set, exact matches with RDKit's InChI rose from 3,851 to 3,856 of
  3,859 with the hydrogen model, with no regressions.
- 3D: `compact_conformer_ensemble` (Rust, Python `Mol.compact_conformer_ensemble`,
  WASM `compact_conformer_ensemble_json`) embeds 50 RDKit-compatible ETKDGv3
  candidates, minimizes them with MMFF94 (UFF fallback) and returns up to 10
  distinct low-energy conformers (energy order, 1.0 Å symmetry-aware RMS
  pruning). On 298 recently released PDB ligands (first released after
  2026-06-01), the 10 returned conformers include one within 1 Å of the
  crystal pose for 201 ligands, against 182 for RDKit 2026.09.3's first 10
  ETKDGv3 conformers and 186 for RDKit's prune-while-embedding recipe
  ([record](benchmarks/2026-12-06-3d-pdb-recent/README.md)).
- Conversion hub: CML reactions (`cmlr`, read and write, with atom maps as
  `mrvMap`), ChemDraw connection tables (`ct`, read and write), GROMOS96
  (`gr96`/`g96`, read and write, nm) and SVG depictions (`svg`; grids and
  reaction schemes). First 1,000 USPTO-50k reactions written and read back
  as CML: 1,000 with atom maps (Open Babel 3.1: 993, no maps). Open Babel's
  CT files for 400 drug-like molecules: chematic reads 397, Open Babel none.
- Conversion hub: ChemDraw binary CDX (`cdx`, read and write; Open Babel
  only reads it). `hub_read_bytes`, `hub_write_bytes` and
  `hub_convert_bytes` take and return a file's bytes; the text API carries
  CDX as base64 (so Python and WASM `hub_convert` read and write it as
  base64).
  `cdx_to_cdxml` and `cdxml_to_cdx` translate between the two encodings.
  `chematic convert` reads and writes `.cdx` files and detects them by
  their header. 400 drug-like molecules written by RDKit 2026.09.3 as CDXML
  and encoded as CDX: chematic reads 400 with stereo, Open Babel 3.1 56;
  RDKit reads the CDX as it reads the CDXML, 400 of 400. CDX written by
  chematic: RDKit reads 400 correctly, Open Babel 399.
- Conversion hub: fingerprint and report writers. `fps` writes chemfp's
  FPS (RDKit Morgan, radius 2, 2048 bits), `fpt` lists each structure's
  Tanimoto similarity to the first as Open Babel does, and `molreport`
  writes Open Babel's per-atom report (formula, mass, atom types,
  hybridization, Gasteiger charges, bonds). On 400 drug-like molecules the
  FPS bits equal RDKit 2026.09.3's Morgan bits for all 400 (Open Babel's
  `fps` has no Morgan type), and the molreport formula matches Open Babel
  3.1 for 400 and every atom type for 395.
- Conversion hub: Open Babel's descriptor and text writers `mna`
  (Multilevel Neighborhoods of Atoms), `mpd` (MolPrint2D), `fix` (SMILES in
  input atom order), `txt` (titles), `nul`, `box` (bounding box corners)
  and `report` (distance matrix, charges, bond angles, torsions). Against
  Open Babel 3.1 on 400 drug-like molecules: `mna` identical for 397, `mpd`
  for 395, `txt` for 400; `fix` keeps every input atom order (400, Open
  Babel 367). On 120 of them embedded in 3D by RDKit: `box` identical, and
  the `report` distances, angles and torsions identical for 120.
- Conversion hub: older program formats `cac` (alias `cache`, CAChe
  MolStruct), `xed`, `fh` (Fenske-Hall Z-matrix), `msms` (MSMS input) and
  Culgi `cof` (read and write, including its formal charges). On 120
  drug-like molecules embedded in 3D by RDKit, against Open Babel 3.1:
  `cac` identical for 120, `xed` for 119, `cof` for 120 apart from the
  Gasteiger charge values; `fh` rebuilds every interatomic distance within
  0.05 Å for 120 (Open Babel 119); Open Babel's `cof` files are read
  correctly for 119 (Open Babel 119), and Open Babel reads chematic's for
  119. A Culgi file without formal charges gets them from valence and from
  what its aromatic rings need to be kekulized.
- Conversion hub: program outputs `acesout` (ACES II / CFOUR) and `aoforce`
  (Turbomole dscf, ridft, grad, aoforce, ricc2, ... outputs), every
  geometry with the final energy, both detected by `-i auto`. cclib
  regression files: CFOUR 25 of 25 right (Open Babel reads 7 and leaves
  their coordinates in bohr), Turbomole 56 of 56 (Open Babel adds atoms to
  every one).

- Atropisomers: CIP P/M labels. `assign_atropisomer_cip` (chematic-chem)
  follows RDKit's new CIP labeler: the top-ranked ligand at each end of the
  axis, P/M from the stored sense, lowercase p/m when exactly one end is
  ranked by a pseudoasymmetric rule, and no label when an end's two ligands
  tie. Python `cip_stereo()` in "accurate" mode lists them keyed like a
  double bond. Two ranking fixes came with it: atropisomer ends expand
  duplicate atoms for bond orders at the root, as RDKit does, and MANCUDE
  now treats a `/` or `\` bond as single, so a ring next to such a bond is
  no longer ranked by its Kekulé form. R/S and E/Z labels are unchanged on
  24,421 molecules (rdkit-js 10k, stress-v1, stereoisomers-v1). Against
  RDKit 2026.09.3 with one random axis per molecule, 6,806 of 6,808
  rdkit-js 10k molecules and 2,317 of 2,372 stress-v1 molecules get the
  same label. Not done: RDKit also uses the other axes of a molecule as
  auxiliary descriptors, so with every axis tagged some labels RDKit gives
  are missing (759 on 10k); two naphthoquinone enaminones differ.

- Conversion hub: Python and WASM callers can set a finite bond-distance
  tolerance for coordinate-based inference; the existing default remains
  0.40 Å.
- Conversion hub: reactions as MDL RXN (`rxn`; V2000 read and write, V3000
  read) and reaction SMILES (`rsmi`; agents, atom maps, titles, CXSMILES
  stereo groups). Components carry `reaction`, `reaction_role` and
  `reaction_title` properties, so they survive a trip through SDF. On 5,007
  USPTO-50k reactions, agreement with RDKit 2026.09.3: RXN read 5,007 with
  atom maps (Open Babel 3.1: 0; 4,789 ignoring maps), RXN rewritten 5,007 vs
  0 (4,816 ignoring maps), reaction SMILES to RXN 5,007 (Open Babel: none).
- Conversion hub: GAMESS (`inp`/`gamin`), GAMESS-UK (`gukin`) and MOPAC
  internal-coordinate (`mopin`) input read and write; Molpro (`mp`), MPQC
  (`mpqcin`), ADF (`adf`) and ACES II (`acesin`) input write. Decks state
  the structure's charge and multiplicity: right for all 9 ions and
  radicals of 399 corpus molecules, where Open Babel 3.1 writes the neutral
  singlet in five of these formats. Reading Open Babel's files: 36 vs 33 of
  45 for each readable format.
- Conversion hub: VASP POSCAR / CONTCAR read and write (`vasp`,
  `poscar`, `contcar`; detected from `POSCAR*`/`CONTCAR*` file names).
  VASP 4 and 5, wrapped species lines, volume and per-axis scale factors,
  selective dynamics and CONTCAR velocities. On 81 pymatgen test files,
  agreement with ASE 3.30: read 81 vs Open Babel 3.1's 80, written and
  read back 81 vs 79.
- Conversion hub: InChI read (`inchi`, chematic's own parser, every build)
  and standard InChI / InChIKey write (`inchi`, `inchikey`) through the
  vendored IUPAC library behind the new `chematic-mol` feature
  `native-inchi`, on by default in the CLI and enabled with the Python
  `native-inchi` build. 3D coordinates go to the library as RDKit and Open
  Babel pass them (new `chematic_inchi::standard_inchi_with_positions`).
  Against RDKit 2026.09.3 on 1,000 corpus molecules chematic ties Open Babel
  3.1 on InChI read (1,000), 2D SDF (997) and 3D SDF (399/399), and is ahead
  on bare XYZ to InChI (381 vs 359 of 399).
- Atropisomers (axial chirality) are read as RDKit 2026.09.3 reads them:
  from wedges next to a single bond between two sp2 ends in V2000/V3000
  MolBlocks (2D drawings and 3D conformers) and from CXSMILES `wU`/`wD`
  fields, with or without a coordinate block. The configuration survives
  edits, hydrogen removal and renumbering, and Python's
  `Mol.rdkit_atropisomers()` lists it as RDKit's `STEREOATROPCW`/`CCW`.
  On biaryls from the rdkit-js 10k corpus, 3,347 MolBlocks (2D, shuffled
  atom order, V3000, 3D) and 302 CXSMILES all match RDKit, and 1,311
  wedged stereocentre blocks gain no atropisomer.
- `rdkit_mol_block_2d` writes atropisomers: the wedge or hash RDKit's
  `MolToMolBlock` picks from the 2D coordinates
  (`WedgeBondFromAtropisomerOneBond2d`: ring bonds first, direction from
  the drawing), started at the axis end, and RDKit's canonical Kekulé
  form for the tagged molecule. Compared with RDKit 2026.03.1 (the
  depiction this writer follows) on the same molecule with its parsed
  wedges cleared, random tags on the rdkit-js 10k corpus give identical
  bond lines in 13,313 of 13,315 blocks whose coordinates agree (stress-v1:
  4,374 of 4,376; in about 40% of them only the atom order of an unwedged
  bond that RDKit's parser reversed differs). chematic does not keep which
  bond carried a parsed wedge, so RDKit's reuse of the input wedge is not
  reproduced.
- `rdkit_cx_smiles` writes atropisomers as RDKit's `MolToCXSmiles` does
  without coordinates (`wU`/`wD` wedges picked by
  `WedgeBondFromAtropisomerOneBondNoConf`), and `rdkit_smiles` /
  `rdkit_cx_smiles` rank atoms with the axial tags as RDKit's canonical
  order does. CXSMILES reading now also follows RDKit where it differed:
  a wedge drawn on an axis keeps the bond direction RDKit's parser gives
  it, an axis on a ring of fewer than 8 atoms is dropped, and a wedge
  replaces the `/` or `\` of its bond (that side of the double bond loses
  its E/Z). With random tags on the rdkit-js 10k corpus (one axis and all
  axes per molecule), 13,589 of 13,616 RDKit CXSMILES round trips give
  RDKit's strings; stress-v1 gives 4,563 of 4,612. The rest are mostly
  multi-fragment salts.
- Conversion hub: SIESTA output (`siesta`: every `outcoor` block in Å,
  Bohr or fractional with the nearest `outcell` cell, else the initial Bohr
  echo or the echoed fdf coordinate block; floating-orbital and ghost sites
  are dropped; final total energy) and GULP output (`got`/`gout`: final
  Cartesian, final fractional, cluster or input asymmetric-unit table with
  lattice vectors; shells dropped; final energy) are read. On the 133 SIESTA
  5 reference outputs chematic reads 132 (the other is a TBtrans run) and
  Open Babel 3.1 19, of which 12 agree: Open Babel keeps floating sites as
  atoms, loses element labels in one and leaves Bohr unconverted in one. On
  5 published GULP outputs: 5 vs 4 (Open Babel drops the elements of
  Na2SO4).
- Conversion hub: Amber PREP residue templates (`prep`, `prepi`, `prepc`;
  internal or Cartesian rows, GAFF and Amber atom types, partial charges,
  residue net charge), Cerius II MSI models (`msi`: bond types, formal and
  partial charges, cell) and ABINIT output (`abinit`: every dataset of the
  last `-outvars` echo, cell = `acell` x `rprim`, `xangst`/`xcart`/`xred`,
  `etotal`) are read. Open Babel 3.1 reads none of 26 antechamber-style
  PREP files (chematic 21, the rest are sulfinate/nitro charges that bare
  coordinates cannot settle); MSI 25 vs 19 of 26; on 28 ABINIT tutorial
  outputs chematic reads all, Open Babel 25, and positions agree with ASE
  on the 15 it reads (Open Babel 13).
- Conversion hub: MacroModel (`mmd`/`mmod`), ChemDoodle JSON (`cdjson`),
  Free Form Fractional (`fract`) and LPMD (`lpmd`) read and write, POS
  reads. Open Babel 3.1's own ChemDoodle JSON (numeric `l` labels, `s`
  wedges) and LPMD headers without `SYM` are read; tetrahedral stereo of
  3D ChemDoodle records comes from the coordinates. Of 26 records Open Babel
  wrote as ChemDoodle JSON, chematic reads 24 back and Open Babel 1; of 45
  written by each tool and read by Open Babel, 42 vs 2. MacroModel: 19 vs 19
  and 37 vs 37.

- Conversion hub, PDB: an explicit-connectivity mode that takes bonds from
  `CONECT` records instead of inferring them from coordinates (Rust
  `HubOptions::pdb_explicit_connectivity`, Python `convert` /
  `read_structures`, CLI `--pdb-explicit-connectivity`, WASM
  `convert_pdb_with_explicit_connectivity`), and per-atom formal charges
  from the PDB charge column are kept (`HubStructure::formal_charges`).
- Plain ETDG embedding (`use_exp_torsion_angle_prefs=True,
  use_basic_knowledge=False`) in Rust, Python and WASM, an option
  combination RDKit supports that chematic used to reject.
- Building blocks for ETKDG version 4: Gaussian torsion profiles with
  ETversion 4 patterns, planarity energy terms, 4D-corrected distance
  restraints, base force-field components and internal constraints in
  sequential ETDG v4. They are not yet a complete ETKDGv4 embedder.
- Opt-in RDKit-view MCS search: graphs are prepared as RDKit sees them, so
  a Kekulé and an aromatic benzene match fully under the bond-order
  comparator.
- `chematic_fp::PharmacophoreFingerprintRecord` (Rust and WASM) reads and
  writes Python's versioned pharmacophore fingerprint records (schema 1,
  2D/3D, v1/v2 layout) and compares them with checked Tanimoto similarity.

- Opt-in MMFF minimization with consistent plane gradients (Rust and
  Python): near-linear geometries where RDKit-compatible plane-gradient
  floors disagree with the energy derivative now converge (a near-linear
  amine fixture goes from 172.85 to 36.40 kcal/mol). The default
  RDKit-compatible minimizer is unchanged.

### Fixed

- Conversion hub CDXML output: SMILES bond directions (`/`, `\`) were
  written as wedges, and rings as aromatic (1.5) bonds without hydrogen
  counts. Output now has wedges only at stereocentres, Kekulé rings and
  hydrogen counts on labelled atoms, as ChemDraw writes them; chematic
  reads back its own drawing of 400 drug-like molecules with every E/Z
  right (394 before).

- Conversion hub, CML: SMILES and other input without coordinates is now
  written without them, as Open Babel does, instead of as a layout that
  fixed E/Z for every undeclared double bond. `hydrogenCount` that the
  valence implies no longer gives bracket atoms in SMILES (`[CH3][OH]`).
  C/T on two double bonds that share a single bond (a diene) could be read
  with the wrong sense on one of them.
- Conversion hub, MOL2 read: Open Babel's sulfoxides (`S.3` with a
  single-bonded `O.co2`) came back as radicals, neutral guanidines and
  amidines typed `C.cat` as cations or zwitterions, and flat phosphorus
  as square-planar stereo. With every hydrogen in the file, formal charges
  now follow from the bonds, and flat coordinates set no polyhedral stereo.
  Open Babel's MOL2 for 400 drug-like molecules read right: from 2D
  (`--gen2D -h`) 387 -> 399 of 400, from 3D with stereo 386 -> 397 (Open
  Babel reading its own files: 400 and 397).
- MRV and KET read: a wedge at a three-coordinate centre with a lone pair
  (a sulfoxide's sulfur) gave the opposite configuration.
- Conversion hub, MOL2: written without hydrogens and with bare element
  symbols as atom types, which RDKit and Open Babel read with wrong charges
  and bond orders (RDKit got none of 400 test molecules right). Files now
  list every hydrogen and carry SYBYL atom types with Kekulé bonds: RDKit
  reads 400 of 400 back right from SMILES input (Open Babel's own MOL2:
  230) and 389 from 3D input (Open Babel's: 228).
- Conversion hub: stereo in the 2D drawing formats. CML now carries
  `atomParity` and `bondStereo` (C/T, and W/H wedges on a drawing), written
  and read in Open Babel's convention, aromatic rings written Kekulé; MRV
  and KET get wedges and mark undeclared double bonds "either" (MRV
  `conventionValue="3"`, KET stereo 3), and read them back. 400 drug-like
  SMILES written and read back (RDKit for MRV, Open Babel for CML): CML 6
  -> 399 (Open Babel's own CML: 327), MRV 324 -> 400.
- `TautomerQuery` is fast again: 1.2.13 built 20–31 broken tautomers for
  some queries (the Kekulé pass kept aromatic atom flags), which made
  matching 2.5–2.7× slower than 1.2.12. The Kekulé pass now clears the
  flags, allene tautomers RDKit never lists are dropped, and a target is
  first screened on the query's element counts and heavy-atom skeleton.
  Matching is now 9–17% faster than 1.2.12 and 1.7–2× faster than RDKit
  2026.09.3, with outputs identical to RDKit on 240,000 comparisons.
- Conversion hub: SDF written from a structure without coordinates (SMILES
  input, say) drew every double bond cis or trans, and readers took that as
  E/Z; double bonds with no declared stereo are now written "either", as the
  Python and WASM `to_mol_block` already did. Laid-out MOL blocks also mark
  double bonds whose substituents differ only by atom-map number.
- Conversion hub: Gaussian, Q-Chem, Jaguar, ORCA, DALTON, Gaussian
  Z-matrix and CRK decks written from a structure with formal charges (an
  SDF anion) took charge 0; they now use the sum of formal charges, and
  Gaussian input also the computed multiplicity.
- Conversion hub, Alchemy: the sulfoxide type `SO` is read as sulfur, and
  written files use types Open Babel knows (`P3`, `Si`, `Na`, ... instead of
  `P`, `SI`, `NA`). On the 45 Open Babel force-field test records chematic
  now ties Open Babel 3.1 both ways (37 vs 37, was 36 and 35).
- Structures whose bonds come from 3D coordinates no longer mark a
  three-coordinate nitrogen as a stereocentre (it inverts; RDKit agrees),
  except in a three-membered ring.
- Reading a 3D V2000/V3000 CTAB without parity or wedge markers now
  assigns stereo from the coordinates as RDKit 2026.09.3
  `Chem.MolFromMolBlock` does. A centre's configuration comes from the
  triple product of its first three neighbours in bond order (RDKit's
  `assignChiralTypesFrom3D`, tolerance 0.1 Å³), so a distorted centre no
  longer comes out as the other enantiomer. Ring and cage atoms that are
  stereocentres only together (the bridgeheads of 1-substituted
  adamantane, 1,4-disubstituted cyclohexanes) are tagged where RDKit's
  perception keeps them. Ordinary ring amines are no longer given a
  configuration (RDKit keeps a three-coordinate nitrogen only in a
  three-membered ring or at a bridgehead). On 2,947 RDKit-embedded
  molecules of the rdkit-js 10k and stress corpora, the CIP labels differ
  from RDKit's for 24 (331 before).
- The same reading now follows the rest of RDKit's
  `assignChiralTypesFrom3D`. Four-, five- and six-coordinate centres of
  phosphorus and heavier elements with trans pairs of neighbours get
  square-planar, trigonal-bipyramidal or octahedral tags with RDKit's
  permutation, instead of a tetrahedral tag. Lone-pair sulfur and selenium
  centres and other tetrahedral centres with a double bond (ring sulfites,
  sulfoxides, P=C) are tagged where RDKit's perception keeps them. A tag
  RDKit would not give (a carbon that donates a dative bond) is dropped,
  and when the first three neighbours are coplanar with the centre, the
  fourth decides. CIP labels and non-tetrahedral tags differ from RDKit's
  for 13 of 2,947 molecules, 7 of them next to a wildcard atom (30 before,
  counting the V3000 blocks).

- Conversion hub, SDF output: dative bonds are written (V3000 when the
  graph has one) instead of becoming single bonds, the V2000 3D writer
  keeps explicit atom valence, and same-format SDF-to-SDF conversion keeps
  the source records (S-groups, haptic annotations, duplicate fields).
- Conversion hub, PDB output: aromatic bonds are Kekulized before `CONECT`
  is written (RDKit read benzene back as cyclohexane), quadruple bonds are
  written, and dative, zero-order and query bonds and fields that do not fit
  the fixed-width columns are refused with an error instead of silently
  changed.
- An unspecified double bond next to a dative bond is written with the
  crossed-bond marker, so readers no longer infer E/Z from the drawing.
- BFGS used the wrong relative-gradient test for negative energies (RDKit
  uses the magnitude), and kept a placeholder energy of 0 when the line
  search stopped before its first trial. MMFF convergence status now agrees
  with RDKit 2026.09.3 on 479 of 479 cases (477 before).
- Checked and quality conformer searches rank and report energies computed
  at the returned coordinates, and a larger `candidate_confs` keeps the
  smaller search's result instead of possibly returning a worse one.
- Rigid alignment (Kabsch) of nearly planar or linear point sets returns an
  orthogonal rotation.
- Accurate CIP and SMILES output keep the configuration of a tagged
  bridgehead nitrogen through the SMILES ring-closure parity convention.
- Kekulization: boron hydrides such as `[bH]` in a ring (standard InChI
  failed), aromatic N/P with an explicit single ring bond (`c1cc-ncc1`) and
  explicit double bonds in simple aromatic carbon rings (`c1=cc=cc=c1`
  gave a different InChI from RDKit) are handled.
- MCS: a malformed query graph whose adjacency is not symmetric is rejected
  with `InvalidGraph`.

- `compact_conformer_ensemble` and constrained embedding no longer report
  success with a UFF field that silently omits atoms without parameters
  (`C[Xe]` returned a near-zero energy); such molecules are refused. When
  no candidate embeds, the ensemble's `force_field` is now
  `NOT_EVALUATED` instead of `MMFF94`.
- Descriptors: charged dummy atoms are included in exact-mass electron
  corrections, and connectivity descriptors no longer return NaN for
  negative valence deltas such as `[BH4-]`.
- SMARTS hybridization and conjugation: dative bonds count only at the
  acceptor (water donating to magnesium was misclassified, which changed
  Gasteiger charges), triple bonds on aromatic ring atoms keep their order,
  compatible coordination stereo is honoured, wildcards are not
  conjugation candidates, radical electrons use the right valence, and
  conjugation uses RDKit's default valences with an aromatic-valence
  fallback when Kekulization fails.

### Changed

- MMFF94 field setup and 3D stereo assignment are faster (1.2.13 was
  1.2–1.8x and 1.15–1.24x slower than RDKit 2026.09.3); outputs are
  bit-identical. Bond-first MCS prunes branches by the bonds still
  reachable, with the same results.
- Internal: duplicated helpers in chematic-mol, chematic-3d and the Python
  and WASM bindings were merged (no behaviour change).

### Compatibility

- Rust: `chematic_mol::hub::HubStructure` gains `formal_charges` and
  `HubOptions` gains `pdb_explicit_connectivity`. Both types implement
  `Default`; code that builds them with `..Default::default()` is
  unaffected, while struct literals that list every field must add the new
  fields. No public Rust item was removed, and the Python and WASM APIs
  only gain functions and options.
- `compact_conformer_ensemble` results with no embedded candidate report
  `force_field` `NOT_EVALUATED`; clients that enumerate the value must
  accept it.

## [1.2.13] - 2026-12-04

### Added

- BigSMILES for linear polymers (Rust `chematic_mol::{parse_bigsmiles,
  read_bigsmiles, write_bigsmiles}`, Python `AnnotatedMol.from_bigsmiles` /
  `to_bigsmiles`). A homopolymer with end groups converts to and from a
  molecule with one CTfile `SRU` S-group (the MOL/SDF, CDXML and RDKit
  `Sg:n` polymer representation); copolymers are parsed but not converted.
  RDKit 2026.09.3 reads the resulting SRU MOL blocks with the same repeat
  unit and crossing bonds ([guide](docs/reference/bigsmiles.md)).
- Any-to-any format conversion hub (`chematic convert -i auto`, `chematic formats`,
  Python `convert` / `read_structures` / `formats` / `detect_format`, WASM
  `convert_formats`, Rust `hub_convert`): Open Babel format IDs and aliases,
  bond and bond-order perception from coordinates, PDB residue templates,
  quantum-chemistry output readers (Gaussian, ORCA, GAMESS, Q-Chem, NWChem,
  Molpro, Jaguar, ADF, CASTEP, pw.x) with banner detection, and 26 more
  formats routed through the existing chematic modules (cif, mmcif, gro, pqr,
  hin, mrv, ket, alc, bgf, c3d1/2, cssr, car, gpr, CONFIG, crk2d/3d, bs,
  caccrt, feat, unixyz, vmol, qcin, jin, pqs, nw), plus MOPAC, DALTON,
  GAMESS-UK, Psi4, OpenMolcas and xtb output readers, and writers for gro,
  pqr, mmcif, hin, car, bgf (DREIDING types), c3d1/c3d2 (MM2 types) and
  DL_POLY CONFIG and XSF. Gaussian cube, LAMMPS data, DL_POLY HISTORY,
  MDFF, ORCA and DALTON inputs, Gaussian Z-matrix (`gzmat`), SHELX
  `ins`/`res`, PubChem XML/JSON (`pc`, `pcjson`, including the `aids` key
  Open Babel writes), PCModel (MMX types) and FASTA are read, and ORCA,
  DALTON, Z-matrix, PCModel, LAMMPS data, MDFF and FASTA are written; FASTA
  output takes residue names from PDB-like input. Multi-molecule CML files read every molecule,
  extended-XYZ `Lattice=` cells are kept, PDBQT input gets the hydrogens
  AutoDock leaves out, and PDBQT output refuses elements without an
  AutoDock type instead of writing `X`. Gaussian logs
  without `Standard orientation` now read `Input orientation`.
- `ReactionTemplateSet` (Rust `chematic_rxn`, Python
  `chematic.ReactionTemplateSet`): many reaction templates judged against
  many molecules for template-based reaction discovery and retrosynthesis
  screening. `reactant_slots` / `get_reactant_slots` list every
  `(template, slot)` a molecule matches (RDKit `IsMoleculeReactant` and its
  `which` list); `applicable_to_pool` / `get_applicable_to_pool` list the
  templates that can run on a molecule pool with the candidates per slot.
  `profile="rdkit"` follows RDKit's reading, `"native"` chematic's
  `run_reactants`. On 51,562 USPTO templates x 1,000 reactants the RDKit
  profile returns the same 30,218 matches as RDKit 2026.09.3 in 0.6 s on one
  thread, versus 94 s for RDKit on 4 processes
  ([record](benchmarks/2026-12-03-reaction-template-set.md),
  [guide](docs/reference/reaction-template-set.md)).
  `chematic_smarts::for_each_embedding_until` is now public.
- RDKit extensions from the release after 2026.09, ahead of that release:
  - Bond ring counts `@{n}`, `@{n-}`, `@{-n}`, `@{n-m}` and CXSMARTS joint
    rings `jr:` through a new, additive API: `parse_cxsmarts_ring_query`
    returns a `CxRingQuery` (`bond_ring_counts`, `joint_rings`) whose
    `find_matches` applies RDKit's ring checks; Python
    `Mol.find_cxsmarts_matches`. Existing types are unchanged:
    `parse_smarts` and `parse_cxsmarts` still reject `@{` and ignore `jr:`.
    A `@{...}` term must be an AND term of its bond (not under `!` or `,`)
    and outside recursive SMARTS. Rings are RDKit 2026.09's ring list
    (relevant cycles). Against an emulation over RDKit 2026.09.3's ring
    information on the RDKit.js 10k corpus, stress-v1 and 10 cages, only one
    ferrocene differs, where RDKit's ring finder handles the metal
    differently (`scripts/validation/rdkit_ring_query_extensions.py`). Bare
    atom indices after a `,` now continue a `^` radical list as well.
  - Unified bridgehead definition: Rust `find_bridgeheads`,
    `bridgehead_atoms`, `num_bridgehead_atoms_v3`; Python
    `Mol.bridgehead_atoms()`, `Mol.find_bridgeheads()`
    (`CalcNumBridgeheadAtoms` 3.0.0). Equal to a port over RDKit 2026.09.3's
    rings on the same corpora (`scripts/validation/rdkit_bridgehead_v3.py`);
    `num_bridgehead_atoms` keeps the 2026.09 definition.
  - RDKit's C++ SA score (`CalcSAScore`): Rust `rdkit_sa_score`,
    `rdkit_sa_score_with_table`, `SaScoreTable` (reads RDKit's
    `fpscores.bin`); Python `Mol.rdkit_sa_score()`. RDKit's fragment table
    (BSD-3, Novartis) is built in with the `rdkit-sa-score-table` feature,
    which the Python package enables (+2.9 MB); WASM does not include it.
    Uses new-perception stereocentres and the smoothing fixed to be
    continuous at 8, as RDKit's next release does. Equal to an emulation on
    RDKit 2026.09.3 (`scripts/validation/rdkit_sa_score.py`) within 1e-9 on
    9,999 of 10,000 RDKit.js molecules (1 ferrocene refused) and 4,049 of
    4,058 stress-v1 molecules (the rest have triple bonds in rings).
    `sa_score`, chematic's own approximation, is unchanged.
- `Mol.rdkit_descriptors()` (Python), `rdkit_descriptor_list_json` (WASM) and
  Rust `rdkit_descriptors` / `rdkit_descriptor_map`: RDKit's full 2D
  descriptor list (`Descriptors.CalcMolDescriptors`, 2026.09.3) in RDKit's
  order, names in `chematic.RDKIT_DESCRIPTOR_NAMES` / `RDKIT_DESCRIPTOR_NAMES`.
  Adds descriptors chematic lacked or defined differently (EState indices,
  `EState_VSA`/`VSA_EState`, `BCUT2D_*`, `Chi0n`..`Chi4n`, `Phi`, `SPS`,
  `Ipc`/`AvgIpc` from the eigenvalue expansion RDKit 2026.09 uses,
  `FpDensityMorgan*`, carbocycle and heterocycle counts, all 85 `fr_*`).
  On the RDKit.js 10k corpus, 210 of 217 descriptors equal RDKit 2026.09.3
  (1e-6) on every row; the other values differ on 7 molecules (a ferrocene
  and six bis-quinolinium macrocycles whose rings RDKit finds with its
  fallback ring finder). [Record](benchmarks/2026-12-03-rdkit-descriptor-list.md).
- Rust `find_mcs_with_comparison_checked` with the non-exhaustive
  `McsAtomComparison` / `McsBondComparison` enums, which add the RDKit FMCS
  modes below without changing `AtomCompare`/`BondCompare`.
- MCS `bond_compare="order"` (`McsBondComparison::Order`, WASM `"order"`): RDKit's
  `rdFMCS.BondCompare.CompareOrder`, the RDKit default, where single and
  aromatic bonds may match each other (benzene and cyclohexane share their
  ring). The existing default `"order_or_aromatic"` corresponds to RDKit
  `CompareOrderExact`. Atom/bond counts equal RDKit 2026.09.3 on 800 random
  RDKit.js-corpus pairs and 150 triples (bond-first objective), also with
  `ring_matches_ring_only` and `any_heavy_atom`.
- MCS `atom_compare="isotopes"` (`McsAtomComparison::Isotopes`, WASM `"isotopes"`):
  RDKit's `CompareIsotopes`, matching atoms by isotope label only (custom atom
  types); query atoms are `[N*]`. Atom/bond counts equal RDKit 2026.09.3 on 300
  random labelled corpus pairs.

### Changed

- **2D/3D pharmacophore fingerprints now encode all 21 feature-type pairs
  (format version 2).** The previous bit layout put pair `(a, b)` at offset
  `6 + (a * 6 + b) * 341`, so only the 6 pairs containing a donor fit in 2048
  bits; o-, m- and p-xylene gave the same fingerprint. Version 2 uses an
  upper-triangle pair index with 24 topological bins (2D) or 36 Euclidean
  bins of 0.5/2.5 Å (3D); the 3D layout is also independent of feature order.
  On the RDKit.js 10k corpus distinct 2D fingerprints rise from 4,232 to 6,025.
  `Mol.pharmacophore_fp`, `pharmacophore_fp_numpy`, `pharmacophore_fp_3d` and
  `pharmacophore_fp_3d_numpy` take `version=` (default 2, exposed as
  `chematic.PHARMACOPHORE_FP_VERSION`); `version=1` reproduces 1.2.12
  fingerprints bit for bit (checked on the 10k corpus). Rust:
  `PharmacophoreFpVersion`, `pharmacophore_fp_2d_with_version`,
  `pharmacophore_fp_3d_with_version`. Store the version with saved
  fingerprints and compare only fingerprints of the same version.
- Python `Mol.cip_stereo()` now uses the accurate CIP engine by default.
  On the pinned stereo differential it matches RDKit 2026.09.3
  `rdCIPLabeler` on every molecule of the rdkit-js 10k corpus (legacy: 112
  differ) and differs on 95 of 10,275 fully specified stereoisomers
  (legacy: 1,543), mostly dative-bond and wildcard molecules. Pass
  `mode="legacy"` for the previous labels.
  [Record](benchmarks/2026-12-03-stereo-rdkit-differential.md).
- `iupac_name_stereo` takes R/S from the accurate engine and returns
  `NotSupported` when a centre is unresolved.

- Faster with identical output (paired fresh-process benchmarks on ChEMBL
  and NCI subsets; records under `docs/benchmarks/`):
  - Python bit vectors: `GetOnBits` about 16-19x, `ToBitString` about 27x,
    bit co-occurrence about 4.5x and sparse Tanimoto matrices 10-18x.
  - mmCIF residue contacts, chain contacts and deposited connections about
    2-2.5x.
  - AutoCorr2D, Wiener and Padmakar-Ivan on molecules with 50+ heavy atoms
    about 6-20x.
  - RDKit-compatible adjacency and topological-distance matrices return
    NumPy arrays directly and use BFS for unit weights: 7-74x on repeated
    calls.
  - `maxmin_picks` and `butina_cluster` compute one fingerprint per molecule
    (about 57-147x); Böttcher complexity about 2x.
  - SASA, GETAWAY and AutoCorr3D about 6-8.5x.
  - Random access into the RDKit-compatible SDF, SMILES and TDT suppliers
    uses a lazy file-position index (5-26x); the index refreshes when the
    file changes.

### Fixed

- Standard InChI writing passes hydrogen atoms of the molecule graph
  (`[2H]`, `[3H]`, `[1H]`, `[H]`) to the InChI library as atoms, as RDKit
  2026.09.3 `MolToInchi` does, instead of folding them into the hydrogen
  count. Double bonds and stereocentres that only deuterium or tritium make
  stereogenic now keep their configuration (`[2H]/C=C/[2H]` gets
  `/b2-1+`, `[2H][C@]([3H])(F)Cl` gets `/t1-/m1/s1`; both were dropped).
  chematic's InChI now equals RDKit's on all 13,858 rdkit-js 10k and
  stress molecules.
- Standard InChI writing passes hydrogens as RDKit 2026.09.3 `MolToInchi`
  does: the InChI library counts hydrogens on C, N, O and the halogens
  unless the atom is a radical (RDKit's `assignRadicals`, including
  hypervalent iodine), and a charge-separated perchlorate is written back
  as `O=Cl(=O)(=O)O` first (RDKit's `rCleanUp`), so perchloric acid and
  perchlorate get the mobile-H layer RDKit writes. On the rdkit-js 10k and
  stress corpora chematic's InChI now differs from RDKit's for 2 of 13,858
  molecules (17 before; both are E/Z on a C=C between deuteriums).
- RDKit 2026.09 parity: `MolHash` `HetAtomTautomerv2` / `HetAtomProtomerv2`
  now follow 2026.09.3 (chiral-neighbour and aromatic-to-exocyclic skips,
  stereo exocyclic double bonds kept); fragment SMILES moves or drops
  double-bond stereo atoms outside the fragment instead of failing
  ("neither end atom traversed"); RDKit ring-class counts and MQN use
  relevant cycles for large macrocycles like `symmetrizeSSSR` in 2026.09.
  Stress-v1 corpus vs RDKit 2026.09.3: hash 3,490 -> 4,056 / 4,058,
  fragment SMILES 4,010 -> 4,058, ring counts and MQN 4,054 -> 4,058.
- RDKit 2026.09 parity for graph descriptors: hybridization (SMARTS `^n`,
  Gasteiger) no longer conjugates radical centres, treats aromatic boron as
  SP and ignores the donor end of dative bonds; PEOE_VSA, BalabanJ and Ipc
  fold explicit `[H]` atoms like RDKit; BertzCT weighs a dative bond as 1
  (RDKit 2026.09 `calcBertzCT`, was the enum value 17); Ipc uses RDKit
  2026.09's eigenvalue expansion, which keeps precision beyond ~80 atoms.
  Stress-v1 vs RDKit 2026.09.3: PEOE_VSA 3,856 -> 4,033 / 4,058, BertzCT
  3,921 -> 4,058, BalabanJ 4,013 -> 4,058, Ipc (within tolerance) 3,979 ->
  4,058.
- Canonical tautomer follows RDKit 2026.09.3 `Canonicalize`: scoring
  terms are pre-screened against the input (`makeOptimizedScorer`), and
  score ties prefer retained stereo before SMILES order
  (`N=C1NC(=O)CS1` -> `N=c1[nH]c(O)cs1`). 10k corpus rows 3,501-10,000:
  6,497 -> 6,500 / 6,500.
- COSMolKit comparison harness supports COSMolKit 0.6.x and no longer lets
  RDKit MMFF typing mutate the molecule used for the UFF reference.
- Accurate CIP on dative-bond molecules matches RDKit 2026.09.3
  `rdCIPLabeler`: a dative bond no longer closes a ring for the small-ring
  E/Z rule, and a tagged carbon with four heavy neighbours (one dative, or a
  metal) and a hydrogen takes the heavy neighbours as ligands
  (`F[C@H](Cl)(Br)->C` is labelled as `F[C@](Cl)(Br)C`). Fully specified
  stereoisomers differing from RDKit: 95 to 14 of 10,275, all wildcard
  abstentions.
- Accurate `cip_stereo()` (Python) and `cip_assignments_accurate_json`
  (WASM) keep the E/Z of a double bond whose first atom is itself an R/S
  centre (`CC/[As@H](C)=N\N`: As S and the bond Z, as RDKit).
- Accurate CIP Rule 2 on isotope-labelled rings follows RDKit's labeler: a
  light label such as `[3cH]` or `[11cH]` ortho to the centre's ring bond
  now ranks as RDKit ranks it (`F[C@H](c1ccccc1)c1cccc[11cH]1` is R).
- Standard InChI writing matches RDKit 2026.09.3 `MolToInchi` for two more
  inputs: a hydrogen bonded to no heavy atom is written as its own component
  (`[Na].[H]` is `InChI=1S/Na.H`; `[H][H]` is `InChI=1S/H2/h1H` instead of an
  error), and isotope labels more than 100 from the average mass use RDKit's
  shift encoding (`[200CH4]` is `/i1-63`). The reader decodes those shifts
  back (`/i1-63` on carbon is mass 200). Sulfoxide and other lone-pair
  centres (`C[S@](=O)c1ccccc1`, esomeprazole) and a CH next to a deuterium
  (`C[C@H]([2H])O`) now keep their configuration in `/t` instead of losing
  it. On the rdkit-js 10k and stress corpora, chematic's InChI differs from
  RDKit's for 17 of 13,858 molecules (76 before), and 13,246 of 13,371 RDKit InChIs read back unchanged
  (13,051 before).
- The pure-Rust InChI reader also restores protonated cations whose
  mobile-H group spans an O and several cationic components under one
  `/p`: all 9,990 ChEMBL and NCI InChIs now write back unchanged.
- MCS `complete_rings_only` now follows RDKit FMCS `CompleteRingsOnly`
  (`checkIfRingsAreClosed`, 2026.09.3). Rings are checked bond by bond on the
  input with the fewest bonds (RDKit's query), so a complete ring whose fusion
  atoms touch a second, partial ring is accepted (methylnaphthalene vs toluene:
  7 atoms, previously 1); two selected fused rings may omit their shared bond;
  ring bonds only match ring bonds; and a lone ring atom is rejected. On 500
  random RDKit.js-corpus pairs with ring-only matching, results differing from
  RDKit dropped from 135 to 1, and from 34 to 0 on 150 triples. The remaining
  differences are one-bond results where RDKit returns a lone atom because
  only its first seed bond is tried.
- Accurate CIP labels P/As centres with a hydrogen and a lone pair
  (`C[P@H]CC`, `C1CC[P@H]C1`) and acyclic pseudo-asymmetric P centres
  (`r`/`s`) as RDKit does; they were reported unresolved.
- `rdkit_stereoisomer_count` no longer counts cumulated double bonds
  (azides, allenes, cumulenes) as stereo flips, matching RDKit's
  `GetStereoisomerCount` (93 of 14,058 corpus molecules differed).
- CXSMILES enhanced stereo groups (`a:`, `o<n>:`, `&<n>:`) are now read
  instead of being dropped. `rdkit_cx_smiles`, `rdkit_stereoisomer_count`
  and `rdkit_stereoisomer_smiles` handle atom groups like RDKit 2026.09.3
  (8,670 corpus molecules: CXSMILES and counts all equal); groups with bond
  members are refused.
- `TautomerQuery` also enumerates the query's Kekulé form, as RDKit does, so
  an aromatic amidine query (`Nc1ncccn1`) reaches its imino tautomer and
  matches fused 2-iminopyrimidines (6 differences from RDKit on the
  rdkit-js 10k corpus, now 0; ChEMBL and stress corpora unchanged).
- The pure-Rust InChI reader restores hydrated metal salts (each water gives
  one proton), N-anions next to a carboxylate, and cations whose charge
  InChI keeps on a ring N or O (acriflavine, Nile blue), and no longer
  builds cyclic allenes outside its radical pass. ChEMBL and NCI InChIs that
  write back unchanged: 9,983 to 9,988 of 9,990; rdkit-js 10k and stress
  InChIs: 13,022 to 13,051 of 13,371 (one new difference, on an InChI that
  RDKit also reads as a carbocation).

## [1.2.12] - 2026-12-03

### Added

- The pure-Rust InChI reader (`parse_inchi`, used where the IUPAC library
  is not linked) now restores full structures: bond orders, charge
  positions, mobile hydrogens, `/p` protons, multi-component InChIs and
  `/t` `/b` `/m` stereo. Of 9,990 ChEMBL and NCI InChIs, 9,983 are written
  back unchanged by the IUPAC library. It may pick another tautomer or
  resonance form of the same InChI than RDKit's `MolFromInchi`. Input that
  fits no structure is now refused instead of returned as a skeleton.

- More Open Babel formats, each with Rust, Python and WASM entry points
  and a reference page linked from the
  [format matrix](docs/reference/format-capabilities.md): Q-Chem
  Cartesian input, ADF Cartesian templates, Molpro angstrom XYZ geometry,
  Jaguar Cartesian input (`&gen`, `&zmat`), PQS inline Cartesian
  templates, DALTON NoSymmetry Cartesian input, CRK 2D/3D, Ball and Stick,
  Cacao Cartesian, MacroModel (`mmd`, `mmod`), PCModel, Open Babel
  Feature (`feat`), MDFF POSFF/CONTFF with optional IONS.POT, and POS
  crystal-basis reading. Each is a bounded subset; unsupported controls
  are refused. Most were checked against Open Babel 3.2.1 on small
  fixtures, and the pages state what remains unverified.
- PubChem compound XML (`pc`) reading and writing, and PubChem JSON
  writing. Existing conformer coordinates can be edited while the source
  record is kept; structural edits are refused.
- CML Reaction (`cmlr`) reading and writing for a bounded single-step
  graph subset, with a separate geometry API that keeps per-atom 2D/3D
  coordinates, the reaction ID and title, and scalar conditions with
  units.
- FPS fingerprint files: editable `parse_fps_document` /
  `write_fps_document` in Rust, Python and WASM. Widths that differ from
  the header and zero-bit headers are refused.
- `chematic format-record` CLI command: inspect a format-specific record
  as JSON, edit permitted fields and write it back, for 19 format IDs.
  See [format-record CLI](docs/reference/format-record-cli.md).
- mmCIF structure workflows in Rust and Python:
  [ligand extraction and residue contacts](docs/reference/mmcif-ligand-workflow.md)
  (`extract_mmcif_ligand`, `mmcif_residue_contacts`),
  [polymer sequences mapped to coordinates](docs/reference/mmcif-polymer-sequences.md)
  (`parse_mmcif_polymers`),
  [biological assemblies, chain contacts and chain superposition](docs/reference/mmcif-assembly-geometry.md)
  (`mmcif_chain_instances`, `mmcif_chain_contacts`, `align_mmcif_chains`),
  [deposited connections](docs/reference/mmcif-deposited-connections.md)
  (`mmcif_deposited_connections`) and
  [secondary structure ranges](docs/reference/mmcif-secondary-structure.md)
  (`mmcif_secondary_structure`). 1STP assembly 1 matches the archived
  RCSB assembly for all 4,004 coordinates.
- Butina clustering on precomputed lower-triangular distances: Rust
  `chematic_chem::butina_cluster_distances` and Python
  `butina_cluster_distances`. Cluster order follows RDKit's default and
  matches RDKit 2026.09.3 on 21 distance tables.

### Changed

- Faster repeated work, with identical outputs on the recorded corpora
  (macOS arm64, CPython 3.12, paired runs against the 1.2.11 wheel):
  SMARTS matching about 2.2x, `SubstructLibrary` construction about 2x,
  substructure replacement 2.1-3.1x
  ([record](docs/benchmarks/2026-12-02-speed-paired/README.md));
  2D pharmacophore fingerprints 23-30x, Bertz CT 2.4-3.2x, MHFP 2.1-2.5x
  ([record](docs/benchmarks/2026-12-02-three-fingerprints/README.md));
  MAP4, Layered and MACCS fingerprints 2.0-2.4x
  ([record](docs/benchmarks/2026-12-02-map4-layered-maccs/README.md)).
  MHFP keeps a bounded per-thread fragment cache (at most 8,192 entries).
- A two-bond side chain on a saturated ring atom can turn 30° to keep its
  tip off an existing bond. This clears the ethyl group in vinblastine.
- Lean 4 now computes the exact default MCS optimum for graphs of up to
  six atoms and compares it with Rust's `Exhaustive` result in both input
  orders (1,266 comparisons, no difference), and proves the SMARTS
  atom-count and implied-element screens sound (4,106 cases checked
  against both Rust matchers). See [formal/graph](formal/graph/README.md).
- The RDKit migration guide records published 1.2.11 against RDKit
  2026.9.3 on 10,000 molecules: Morgan fingerprints and ten SMARTS queries
  agree on all rows, the compatible canonical tautomer on 9,997.

### Fixed

- `parse_inchi` applies the isotope layer (`/i1+1`, `/i1D3`, `/i/hD2`).
  It used to drop every real isotope layer.
- MCS with `ring_matches_ring_only` now compares ring-bond membership as
  well as atom membership and preserves both constraints in returned SMARTS.
- Annotated MOL writes report molecule properties the block cannot carry,
  and SDF writes report data items that cannot be represented. Invalid or
  empty data names, line-ending CR, and record delimiter lines are reported.
  Changed titles and comments are reported, and comment line breaks no longer
  break the CTfile header.
- 2D depiction keeps a terminal substituent clear of nearby bonds when
  rotating it to remove a crossing, including a methyl group in paclitaxel.
- In [K(18-crown-6)]+ the six coordination bonds meet inside the crown
  without crossing the ether ring.
- CDXML collection edits (`InsertObject`, `RemoveObject`) on any page after
  the first failed to find their target page.
- 3D connectivity-ordered ring growth could stop before every fused ring
  was placed and leave fused rings to a defensive fallback.

## [1.2.11] - 2026-12-01

### Added

- PubChem compound JSON reading (Open Babel `pcjson`). Rust
  `chematic_mol::{parse_pubchem_json, PubchemCompound}` with
  `to_molecule`, Python `parse_pubchem_json`, WASM
  `parse_pubchem_json_json`. Numeric or named enum codes, all conformers,
  source object kept; equal to PubChem's own connectivity SMILES on 122 of
  122 real records and to Open Babel 3.1.0 on 171 of 171.
- Chem3D Cartesian reading and writing (Open Babel `c3d1`, `c3d2`). Rust
  `chematic_mol::{parse_chem3d, write_chem3d, Chem3dRecord}`, Python
  `parse_chem3d`/`write_chem3d`, WASM
  `parse_chem3d_json`/`write_chem3d_from_json`. Atoms with type numbers
  and neighbor lists in Open Babel's columns; 46 of 46 files read and
  rewrite unchanged, equal to Open Babel 3.1.0 on the 45 it finishes.
- Biosym / Materials Studio CAR reading and writing (Open Babel `car`,
  which only reads it). Rust
  `chematic_mol::{parse_biosym_car, write_biosym_car, BiosymCarRecord}`,
  Python `parse_biosym_car`/`write_biosym_car`, WASM
  `parse_biosym_car_json`/`write_biosym_car_from_json`. Header, PBC cell
  and molecules of atoms with residue, potential type, element and charge.
- CSSR reading and writing (Open Babel `cssr`, which only writes it). Rust
  `chematic_mol::{parse_cssr, write_cssr, CssrRecord}`, Python
  `parse_cssr`/`write_cssr`, WASM `parse_cssr_json`/`write_cssr_from_json`.
  Cell, space group, fractional or Cartesian atoms, neighbor lists and
  charges; 120 of 121 real files read and rewrite unchanged, equal to
  chemfiles 0.10.4 on the 67 it reads.
- Alchemy reading and writing (Open Babel `alc`). Rust
  `chematic_mol::{parse_alchemy, write_alchemy, AlchemyRecord}`, Python
  `parse_alchemy`/`write_alchemy`, WASM
  `parse_alchemy_json`/`write_alchemy_from_json`. Typed atoms and bonds in
  Open Babel's columns; equal to Open Babel 3.1.0 on 24 of 24 files read.
- Q-Chem log reading (Open Babel `qcout`). Rust
  `chematic_mol::{parse_qchem_output, QchemOutput}`, Python
  `parse_qchem_output`, WASM `parse_qchem_output_json`. Every orientation
  frame with its SCF energy, charge and multiplicity; equal to cclib 1.8.1
  on all 55 of its Q-Chem test logs.
- Jaguar log reading (Open Babel `jout`). Rust
  `chematic_mol::{parse_jaguar_output, JaguarOutput}`, Python
  `parse_jaguar_output`, WASM `parse_jaguar_output_json`. Input,
  symmetrized, step and final geometries with SCF energies, LMP2 energies,
  charge and multiplicity; equal to cclib 1.8.1 on the 27 of its 30 Jaguar
  test logs it reads.
- Molpro output reading (Open Babel `mpo`). Rust
  `chematic_mol::{parse_molpro_output, MolproOutput}`, Python
  `parse_molpro_output`, WASM `parse_molpro_output_json`. `ATOMIC
  COORDINATES` and optimization geometries, every `!` energy line, charge
  and multiplicity; equal to cclib 1.8.1 on the 33 of its 42 Molpro test
  files it reads.
- ADF output reading (Open Babel `adfout`). Rust
  `chematic_mol::{parse_adf_output, AdfOutput}`, Python `parse_adf_output`,
  WASM `parse_adf_output_json`. `ATOMS` table, optimization steps, step and
  bonding energies, charge and multiplicity; equal to cclib 1.8.1 on the 20
  of its 22 ADF test outputs it reads. Open Babel 3.1.0 reads 4 of the 22.
- NWChem log reading (Open Babel `nwo`). Rust
  `chematic_mol::{parse_nwchem_output, NwchemOutput}`, Python
  `parse_nwchem_output`, WASM `parse_nwchem_output_json`. Every geometry
  table with its SCF/DFT energy, total energies (SCF, DFT, MP2, CC),
  energy-gradient tables (BOMD trajectories), charge and multiplicity;
  equal to cclib 1.8.1 on all 37 of its NWChem test logs. Open Babel 3.1.0
  prints broken coordinates for geometry optimizations.
- GAMESS (US) / Firefly log reading (Open Babel `gamout`). Rust
  `chematic_mol::{parse_gamess_output, GamessOutput}`, Python
  `parse_gamess_output`, WASM `parse_gamess_output_json`. Input geometry,
  every optimization step with its SCF energy, charge and multiplicity;
  equal to cclib 1.8.1 on all 37 of its GAMESS/Firefly test logs.
- CASTEP `.castep` output reading (Open Babel `castep`). Rust
  `chematic_mol::{parse_castep_output, CastepOutput}`, Python
  `parse_castep_output`, WASM `parse_castep_output_json`. Every run and
  ionic step with cell, energies, force tables and stress; equal to ASE 3.30
  on all 144 frames of 13 real files. Open Babel 3.1.0 returns the starting
  structure of optimizations and MD runs.
- Quantum ESPRESSO `pw.x` output reading (Open Babel `pwscf`). Rust
  `chematic_mol::{parse_pwscf_output, PwscfOutput}`, Python
  `parse_pwscf_output`, WASM `parse_pwscf_output_json`. Every configuration
  of relax/vc-relax/md runs with cell, energy, forces and stress; all 282
  QE test-suite outputs read, geometry/forces/stress equal to ASE 3.30 on
  every file ASE reads. Open Babel 3.1.0 leaves `bohr` positions unconverted.
- SHELX `.ins`/`.res` reading (Open Babel reads them too). Rust
  `chematic_mol::{parse_shelx, write_shelx, ShelxDocument}`, Python
  `parse_shelx`/`shelx_geometry`, WASM `parse_shelx_json`/`shelx_geometry_json`.
  `=` continuations, `FVAR` free-variable codes, `PART`/`AFIX` and `Q` peaks
  are handled; lines are kept byte for byte. Equal to ASE 3.30 on 7/7
  AIRSS-style files; Open Babel 3.1.0 reads none of them and drops the atom
  after each `=` continuation in SHELXL-style files.
- XCrySDen XSF / AXSF read and write (Open Babel reads them only). Rust
  `chematic_mol::{parse_xsf, write_xsf, XsfRecord}`, Python
  `parse_xsf`/`write_xsf`/`xsf_frame_geometry`, WASM
  `parse_xsf_json`/`write_xsf_from_json`/`xsf_frame_geometry_json`. Every
  AXSF frame, per-step cells and forces are kept; frames match ASE 3.30 on
  18/18 frames. Open Babel 3.1.0 merges all `PRIMCOORD` frames of an AXSF
  file into one molecule and returns the third of four `ATOMS` frames.
- Gaussian formatted checkpoint (`.fchk`) read and write (Open Babel reads
  it only). Rust `chematic_mol::{parse_fchk, write_fchk, FchkRecord}`,
  Python `parse_fchk`/`write_fchk`/`fchk_geometry`, WASM
  `parse_fchk_json`/`write_fchk_from_json`/`fchk_geometry_json`. Every
  section is kept with real numbers as source tokens, so the 74 cclib test
  files (Gaussian 09/16, Q-Chem) are rewritten byte for byte (3 CRLF files
  after line-ending normalization); atomic numbers and coordinates match
  cclib 1.8.1 and Open Babel 3.1.
- FASTA files and one-letter sequences (Open Babel `fasta`, RDKit
  `MolFromSequence`/`MolFromFASTA`/`MolToSequence`/`MolToFASTA`). Rust
  `chematic_mol::fasta::{sequence_to_molecule, read_annotated_fasta,
  molecule_to_sequence, write_annotated_fasta}`, Python
  `AnnotatedMol.from_sequence/from_fasta/to_sequence/to_fasta`, WASM
  `AnnotatedMolHandle.from_sequence/from_fasta/to_sequence/to_fasta_json`.
  L/D peptides, RNA and DNA with RDKit's ten flavors build the same graph,
  atom order and residue labels as RDKit 2026.09.2 on 20,160 random and
  single-residue sequences. Every record of a multi-record file is read
  (RDKit reads one and crashes on a second header); whitespace inside a
  sequence line is ignored and unknown letters are refused with their
  line and column.
- MDL RXN V3000 read and write (Rust `chematic_mol::{parse_rxn_v3000,
  write_rxn_v3000}`, Python `chematic.to_rxn_file(..., v3000=True)`).
  `parse_rxn_file` and `chematic.from_rxn_file` now accept `$RXN V3000`.
  Tetrahedral and double-bond stereo, enhanced stereo groups (`a`/`&n`/`on`)
  and agents survive the round trip. RDKit 2026.09.2's V3000 RXN writer emits
  zero coordinates without wedges, so its own round trip loses this stereo
  (rdkit/rdkit#9764). RDKit reads chematic's V3000 RXN blocks back with
  the same stereo.

### Changed

- Faster Crippen LogP / MR and rotatable-bond counts. Crippen atom typing
  skips patterns whose first atom pins another element and reuses its search
  plans across molecules (new `chematic_smarts::AnchoredQuerySet`); the
  strict rotatable-bond pattern evaluates each atom predicate once per atom
  instead of once per bond. Output is identical on 20,000 molecules from
  the RDKit.js, ChEMBL and NCI corpora; on ChEMBL, LogP is about 25% and
  rotatable bonds about 15% faster per molecule.
- Faster first-call MACCS keys and QED: MACCS matches its existence keys
  as one compiled `SmartsSet` and decides the `*1~*~...~1` ring-size keys
  with a direct simple-cycle search; QED counts its structural alerts with a
  compiled `SmartsSet`. Both give exactly the per-pattern answers (identical
  output on 20,000 molecules from the RDKit.js, ChEMBL and NCI corpora). On
  the first 1,000 RDKit.js rows, MACCS takes about 26% fewer instructions
  and QED about a third less time.
- Faster RDKit-compatible BFGS (ETKDG embedding, MMFF94 and UFF
  minimization): the inverse-Hessian products sum eight rows at once as
  independent chains, and the Hessian update shares one pass over the matrix
  with the new search direction. UFF's van der Waals powers inline. Every
  sum keeps RDKit's order, so coordinates, energies and statuses are
  bit-identical. On the 65 macrocycle/flexible molecules of the unseen 3D
  set, 10-conformer ETKDG takes 150 s instead of 203 s (RDKit 2026.9.3:
  165 s on the same host; median per-molecule ratio to RDKit 0.86, down
  from 1.00). On 210 drug-like ligands, embedding is 11% faster and UFF 17%.
- Faster RDKit-compatible stereo perception, which the first
  `useChirality=True` match on a molecule pays: the relevant-cycle search
  visits only the biconnected blocks through each root and keeps small
  bitsets off the heap, CIP rank refinement extends only tied atoms, and a
  chiral match checks parity and E/Z sides before computing the target's
  stereo. On the ChEMBL 5k corpus the perception the first chiral query
  triggers takes 18% fewer instructions. Outputs are unchanged: relevant
  cycles, SSSR, legacy stereo and RDKit canonical SMILES of 25,000 corpus
  molecules, and 400,000 chiral match results, are byte-identical before
  and after.
- Faster ETKDG embedding and RDKit-compatible BFGS minimization (ETKDG
  distance-geometry and ETK stages, MMFF94): the BFGS inverse-Hessian update
  stores and updates only the upper triangle and reads it contiguously, and
  the distance-geometry eigenvector product reads the packed matrix row by
  row. Each sum keeps RDKit's order, so coordinates, energies and statuses
  are bit-identical; on the 300-row published 3D lane, embedding plus MMFF
  took 35% less time, and the slowest rows (peptides, actinomycins) about
  half the time.

### Fixed

- `chematic-depict` now ships the CoordGen copyright and license with its
  adamantane drawing. The notice was missing from the 1.2.10 crate archive.
- `chematic-depict` no longer redraws a bridged ring system into a drawing
  with more close atoms than its polygon drawing. Substituents count too:
  each substituted ring atom gets a stub one bond out. This fixes
  alpha-pinene and bicyclo[1.1.1]pentane (a close pair since 1.2.10) and
  ginkgolide B (two close pairs and three atoms on bonds, now one and none).
- Annotated MOL/SD writes found by a read, edit, write and re-read run over
  the RDKit and Indigo test-data files
  ([record](validation/annotated-io-real-files-2026-11-30.md)): deleting an
  atom now reports dropped `PATOMS`, `CBONDS` and `XBHEAD` entries; a V3000
  S-group left with no atoms is written with `ATOMS=(0)` instead of an
  unreadable line; V2000 requests for molecules over 999 atoms or bonds are
  written as V3000; `M  SDI` bracket coordinates that do not fit the F10.4
  columns are reported instead of written; "either" double bonds stay
  marked either. No write in that run was refused, and every output was
  readable again with every loss named in `omitted`.
- Annotated MOL/SD reads and writes keep CTfile query atoms: atom lists
  (V2000 `L` with `M  ALS` or the old list block, V3000 `[C,N,O]` /
  `"NOT [C,N,O]"`) as wildcard atoms with the new `ctfile:atom_list`
  property (`chematic_mol::annotated_io::ATOM_LIST_PROPERTY`), and V2000
  `M  SUB`/`M  RBC`/`M  UNS` as `SUBST`/`RBCNT`/`UNSAT` in `ctfile:v3000`.
  Both writers put them back. The annotated reader no longer takes
  `M  SUB` for an S-group line. Real-file records RDKit reads but chematic
  refused: 45 to 29.
- MOL/SD readers accept spellings RDKit reads: `D`/`T` atom symbols
  (hydrogen with mass 2/3), element symbols in the wrong case (`BR`), a
  V2000 counts line with no version tag, V3000 continuation lines that split
  a token (joined literally, as the CTfile spec says), V3000 S-group
  `DEFAULT` lines, a V3000 CTAB with no `BOND` block, and a V3000 S-group
  with no `ATOMS=`. On the RDKit and Indigo test-data files, records RDKit
  reads but chematic refused fell from 72 to 45, with no re-read refusal or
  silent loss in the annotated round trip
  ([record](validation/annotated-io-real-files-2026-11-30.md)).
- The V2000 reader now applies `M  RAD` radicals (doublet and triplet) to
  hydrogen counts instead of ignoring them.
- Tautomer enumeration now follows RDKit's enamine-to-imine transforms: an
  N-H moves onto carbon from an `NH2` or `NH`-aryl donor, or onto an acyclic
  CH2/CHR with no heteroatom neighbour, and never across a nitrogen
  (hydrazone to azo). `TautomerQuery` now agrees with RDKit 2026.09.3 on
  every imine and enamine comparison in the ChEMBL, NCI and rdkit-js 10k
  lanes (25 mismatches before), and the 8 `useChirality` tautomer false
  positives on ChEMBL are gone. **Behaviour change:** `canonical_tautomer`
  changes for 700 of 14,625 corpus molecules; agreement with RDKit's
  canonical tautomer rises from 10,901 to 11,443
  ([details](docs/reference/substructure-edits.md)).
- Per-pair SMARTS matching (`SmartsQuery.matches`, `has_match_perceived`)
  no longer builds the `SmartsSet` atom labels for every call. 1.2.10 built
  them for each search plan, which made per-pair matching about 10% slower
  than 1.2.9 (946 RDKit-wheel SMARTS x 3,000 molecules: 1.2.9 faster in 7
  of 7 blocks). The labels are now built on first use, and the
  instruction count is back below 1.2.9's.
- Methenamine's nitrogen labels no longer collide. The adamantane template
  from #1392 put two bridgeheads 0.57 bond lengths apart, so hexamine's N
  labels overlapped. The template is now CoordGen's drawing moved by at most
  0.23 bond lengths per atom: bridgeheads at least 0.9 bond lengths apart,
  every atom at least 0.43 bond lengths from bonds it is not on, every bond
  within 2 % of the bond length. Contributed by @BridgEnzo.

## [1.2.10] - 2026-11-30

### Added

- `SmartsSet` (Rust `chematic_smarts::SmartsSet`, Python `chematic.SmartsSet`):
  compile many SMARTS once and report which occur in each molecule, with
  exact atom-label / bond / path screens and parallel
  `get_matches_many` / `get_matches_smiles` in Python. Results equal
  per-pattern matching; on 50,000 reaction templates x 1,000 reactants it
  takes 0.67 s on one thread versus 91 s per pair, with the same 27,723
  pairs as RDKit 2026.09.2 ([record](benchmarks/2026-11-30-smarts-set.md),
  [guide](docs/reference/smarts-set.md)).
- `chematic_perception::relevant_cycle_count` counts relevant cycles
  without listing them, in polynomial time and memory. `Mol.num_rings`
  (RDKit `CalcNumRings`) now uses it. Before, a molecule with more than
  10^6 relevant cycles silently fell back to the legacy symmetrized SSSR
  (80 instead of 1,048,596 for 20 fused bicyclo[2.2.2]octane units, after
  9 s). Now it returns RDKit 2026.09's count in milliseconds; listing the
  same cycles takes RDKit GiBs of memory (rdkit/rdkit#9756).
  `num_rings` agrees with RDKit 2026.09.2 on all 41,041 molecules of the
  rdkit-js 10k, candidates, ChEMBL, NCI, census and stress corpora.
- `Mol.bottcher_complexity` and `Mol.bottcher_complexity_terms()` (Rust
  `chematic_chem::bottcher`): Böttcher molecular complexity (J. Chem. Inf.
  Model. 2016, 56, 462), which RDKit does not provide (rdkit/rdkit#5678).
  It matches the eight reference scores from the `bottchscore`
  documentation, including the paper's Fig. S6 value. Kekulé and aromatic
  spellings, and atom order, do not change the score. See
  [Böttcher complexity](docs/reference/bottcher-complexity.md).
- `SaltRemover` (Python `chematic.SaltRemover`, Rust
  `chematic_chem::salt_remover`): RDKit's `SaltRemover` with its default
  `Salts.txt` list, `dontRemoveEverything` and `useChirality`.
  `strip_mol_with_deleted` also reports how many fragments each salt
  pattern removed and which ones (canonical SMILES with counts), which
  RDKit's `StripMolWithDeleted` does not. On 6,672 comparisons
  (`scripts/validation/rdkit_salt_remover_differential.py`, rdkit-js 10k
  rows with added counterions), the stripped molecule, deleted patterns
  and counts match RDKit 2026.09.2. The 2 that differ come from RDKit
  rewriting perchlorate as charge-separated when it parses the input. See
  [salt remover](docs/reference/salt-remover.md).
- Core-constrained embedding, as RDKit's `coordMap` and
  `AllChem.ConstrainedEmbed`: `Mol.rdkit_embed_with_coord_map`,
  `Mol.rdkit_embed_multiple_confs_with_coord_map` and
  `Mol.rdkit_constrained_embed` (Rust
  `chematic_3d::rdkit_embed::rdkit_embed_molecule_with_coord_map`,
  `rdkit_embed_multiple_confs_with_coord_map`, `rdkit_constrained_embed`).
  On 12 molecule–core pairs the core distance error and `EmbedRMS` match
  RDKit 2026.09.2; see [core-constrained embedding](docs/reference/constrained-embedding.md)
  and the [record](benchmarks/2026-11-30-coord-map-embed.md).
- `rdkit_embed_multiple_confs(..., prune_rms_thresh=, use_symmetry_for_pruning=)`
  and `Mol.rdkit_prune_conformers_by_rms` apply RDKit's `pruneRmsThresh`
  rule (Rust `chematic_3d::rdkit_prune_conformers_by_rms`). Given the same
  conformers, the kept indices match RDKit 2026.09.2 with and without
  symmetry.
- [3D by category](benchmarks/2026-11-29-3d-categories-v128.md) record and
  `scripts/benchmarks/bench_3d_categories.py`: bridged, cage, small-ring,
  macrocycle and reference ensembles from the 1.2.8 wheel versus RDKit
  2026.09.2.
- Force-field restraints and fixed points, as in RDKit's `ForceField`:
  `MolecularForceField.add_fixed_point`, `add_distance_constraint`,
  `add_angle_constraint`, `add_torsion_constraint` and
  `add_position_constraint` (RDKit argument order, including `relative`),
  plus `restraint_counts`, `fixed_points` and `clear_restraints`, for
  MMFF94, MMFF94s and UFF. Rust: `RdkitMmffField::restraints_mut` /
  `RdkitUffField::restraints_mut` and `chematic_ff::rdkit_restraints`.
  Energies, gradients and minimized coordinates match RDKit 2026.09.2; see
  [force-field restraints](docs/reference/force-field-restraints.md).

- `TautomerQuery` takes `use_chirality` (Rust
  `substruct_matches_with_chirality` / `is_substruct_of_with_chirality`,
  Python `use_chirality=`): stereo on atoms and bonds that are the same in
  every tautomer must agree, as in RDKit's `TautomerQuery` template.
- `scripts/validation/rdkit_substruct_chirality_scope.py`: `useChirality`
  differential by category (symmetric, partial, unspecified, E/Z, atom-order
  permutation, heteroatom, tautomer) with false positives and false
  negatives counted separately; results and known differences in
  [substructure edits](docs/reference/substructure-edits.md#validated-scope).

- `chematic_mol::annotated_io` connects metadata-preserving edits to files:
  `read_annotated_mol` / `write_annotated_mol` (MOL V2000 and V3000),
  `read_annotated_sdf` / `write_annotated_sdf` and `read_annotated_cdxml` /
  `write_annotated_cdxml` load a document into an `AnnotatedMolecule`, and
  save it with its S-groups, coordinates, properties and source mapping.
  V2000 S-groups, which the plain MOL reader drops, are now typed. Writers
  return what the target format cannot hold instead of dropping it. Checked
  against RDKit 2026.09.2 after reversing the atom order.
- `SGroupIndexField` and `AnnotatedMolecule::add_sgroup_index_field`: S-group
  fields that name atoms or bonds (attachment points `SAP`, `PATOMS`,
  `CSTATE`, `XBCORR`, `XBHEAD`, `CBONDS`) are renumbered by every edit,
  instead of being copied as stale index text.
- Python `AnnotatedMol.from_molblock` / `to_molblock` / `from_sdf` / `to_sdf` /
  `from_cdxml` / `to_cdxml` / `sgroup_index_fields` and the matching WASM
  `AnnotatedMolHandle` methods read and write the same files from Python and
  JavaScript.

### Fixed

- `mol_substruct_matches(..., use_chirality=True)` (and the chiral
  `SubstructLibrary` / `TautomerQuery` paths) compute a target's RDKit
  legacy stereo only when a complete embedding has to be checked, and skip
  it for molecules with no tetrahedral tag or E/Z marker. On 3,000 rows of
  the rdkit-js 10k corpus, stereo queries go from ~205 ms to ~48 ms and
  queries without stereo cost the same as `use_chirality=False`; results
  are unchanged (#1390). The perception result is memoized on the
  molecule, so further queries on the same target (or the same Python
  `Mol`) cost about the same as `use_chirality=False`.
- `write_cdxml` draws each tetrahedral centre with its own wedge, chosen on
  the given coordinates and checked by re-reading as the MOL writers do.
  A parsed molecule's stored wedges (non-directional `Bold`/`Hash` glyphs,
  or a wedge whose narrow end is on another centre) could read back with
  the stereo moved; every molecule of the CDXML corpus now keeps its
  canonical SMILES through parse → write → parse (#1333).
- 2D depiction: a ring system whose polygon drawing stretches a bond more
  than 35 % (the pyranoses of alpha-cyclodextrin, sirolimus) is now redrawn
  by stress majorization; alpha-cyclodextrin's worst bond goes from 3.1 to
  within 1.35 bond lengths. Ported from #1395 by @BridgEnzo.
- `TautomerQuery` keeps one tautomer per constitution, so a tautomer that
  only relabels equivalent atoms no longer duplicates matches.
- 2D layout of cages and bridged ring systems (#1393): polyhedral cages
  (cubane, prismane, dodecahedrane, C60) and bridged systems that stress
  majorization cannot untangle (twistane, diamantane, basketane) get a
  Schlegel drawing (one face outside, the rest by a weighted Tutte
  embedding), with no crossing bonds, no atom on a bond and no atoms closer
  than half a bond; a substituted face is preferred as the outer one. The
  redraw of bridged systems now also counts atoms on bonds and crossings,
  not only close pairs (morphine, artemisinin). Bonds of a Schlegel drawing
  are uneven by design (C60 up to about 5.7 bond lengths).
- Peri-fused systems (pyrene, coronene, kekulene) close with regular
  hexagons (#1387, #1388), and adamantane-type cages use CoordGen's template
  with every bond within 10 % of the bond length (#1392). Contributed by
  @BridgEnzo.
