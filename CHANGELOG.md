# Changelog

This file summarizes user-visible changes. Exact validation and performance claims belong to dated records tied to the artifact, corpus, comparator, options and host.

Older notes are preserved in the [v1.3.0–v1.3.9 archive](docs/archive/changelog-v1.3.0-through-v1.3.9.md), [v1.2.10–v1.2.13 archive](docs/archive/changelog-v1.2.10-through-v1.2.13.md), [v1.2.0–v1.2.9 archive](docs/archive/changelog-v1.2.0-through-v1.2.9.md), [v1.0.42–v1.1.9 archive](docs/archive/changelog-v1.0.42-through-v1.1.9.md) and [earlier archive](docs/archive/changelog-through-v1.0.41.md). Tagged releases and [GitHub Releases](https://github.com/kent-tokyo/chematic/releases) retain publication history.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and public releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Gasteiger charges store each molecule's bonds in one list (same charges,
  less allocation), and the instruction count gate also covers Gasteiger
  charges and 2D layout.
- Python `resonance_structures_batch`; it and `gasteiger_reports` release the
  GIL and honour Ctrl-C between blocks of 64 molecules. `from_ccd_stereo`
  releases the GIL. Resonance, Gasteiger reports and CCD stereo have shared
  Rust, Python, Node and WASM fixtures, listed with the other shared
  operations in `docs/reference/binding-operations.md`.
- 2D layout: a macrocycle (a ring of 12 or more atoms) whose drawing still
  has overlapping atoms, crossing or uneven bonds gets a final relaxation,
  used only when it has fewer of them and keeps every double bond's sides.
  Other drawings are unchanged.
- CCD templates with stereochemistry, in four modes: coordinates, coordinates
  checked against `pdbx_stereo_config`, declared labels, and strict consensus
  that refuses any declared label the coordinates do not confirm
  (`CcdComponent::to_molecule_with_stereo`,
  Python `from_ccd_stereo`, WASM `ccd_stereo_json`). `to_molecule` and
  `from_ccd` are unchanged.
- Gasteiger charges with inputs: per-atom `(a, b, c)` parameters, initial
  charges and iteration count, with unparameterized and non-finite atoms and
  the four charge extrema (`gasteiger_charges_with`, Python
  `Mol.gasteiger_report` and `gasteiger_reports`, WASM
  `gasteiger_report_json`). The default charges are unchanged.
- General resonance enumeration over conjugated systems, ported from RDKit's
  `ResonanceMolSupplier` (BSD-3-Clause): Rust `enumerate_resonance`, Python
  `Mol.resonance_structures` and WASM `resonance_structures_json`, with the
  same five flags, structure and step limits, and a status that says when the
  list is incomplete. Unlike RDKit, output structures never gain or lose
  hydrogens, so they can differ on atoms left without an octet when incomplete
  octets or unconstrained cations are requested.

### Performance

- `pka_acid`, `pka_base` and `pka_both` scan a molecule once and reuse the
  result, so `Mol.descriptors()`, logD, CNS MPO and hERG no longer repeat the
  SMARTS scan.
- Python `Mol.retro_disconnect` scores each distinct precursor once, and
  `Mol.descriptors()` reuses its dictionary keys. On 200 ChEMBL molecules both
  methods took about 10% less time in a same-machine source comparison with
  identical output.

### Added

- Substructure-key fingerprints: PubChem 881 keys (`pubchem_fp`, checked
  against PubChem's own fingerprints of 3000 compounds: 2864 identical) and
  Klekota-Roth 4860 keys (`klekota_roth`), in `chematic-fp`, as `Mol` methods
  and as `chematic.bulk` matrices.
- The Gobbi-Poppinger 2D pharmacophore fingerprint (`gobbi_pharm2d`), with the
  same bits as RDKit's `Gobbi_Pharm2D.factory`.
- The 1613 Mordred 2D descriptors (`chematic_chem::mordred`, `Mol.mordred()`),
  following mordredcommunity 2.1.0, and the 213 3D ones from coordinates
  (`Mol.mordred_3d(coords)`). `chematic.bulk.mordred` computes the 2D set
  in parallel.
- `chematic.bulk.ecfp4`, `maccs`, `pubchem_fp` and `klekota_roth` also take
  `Mol` objects, and build their matrices faster.
- `chematic-fp`: exact MinMax and dot-product Tanimoto for sparse count
  fingerprints (`count_minmax_tanimoto`, `count_dot_tanimoto`).
- `chematic-fp`: `fingerprint_quality` reports Morgan collisions, separating
  those caused by folding from those of the representation itself.
- `chematic-fp`: `CountSketchIndex` shortlists neighbours of a count
  fingerprint with a CountSketch and scores them exactly.
- `chematic.upgrade.profile("1.4.1")`.
- CDXML reading takes a tetrahedral centre from `Geometry="Tetrahedral"` and
  `BondOrdering` when the wedges do not state it, and reports
  `bond_ordering_wedge_conflict` when the two disagree (#2677).
- [SMILES stereochemistry examples](validation/opensmiles_stereo/README.md) with reproducible comparisons of ring closures and triene round trips across five toolkits.
- `Molecule::remove_bonds`. `fragment_single_bonds_checked` uses it: on a
  4,096-atom chain, 1,024 cuts take 0.19 ms instead of 13.7 ms (one Linux
  container, best of 15). Results are unchanged.
- `rdkit_compat`: `rdBase.DisableLog`, `EnableLog` and `BlockLogs`, the
  `Chem.CHI_*` constants, and the `DataStructs.cDataStructs`, `rdGeometry` and
  `rdChemReactions` and `Avalon.pyAvalonTools` import paths.
- `rdkit_compat`: UFF optimization (`UFFOptimizeMolecule`,
  `UFFOptimizeMoleculeConfs`, `UFFHasAllMoleculeParams`), alignment
  (`rdMolAlign.AlignMol`, `AlignMolConformers`, `GetBestRMS`, `CalcRMS`,
  `GetAlignmentTransform`, `GetBestAlignmentTransform`,
  `GetAllConformerBestRMS`; `AllChem.GetConformerRMS`, `GetConformerRMSMatrix`)
  and `rdShapeAlign.AlignMol`, with RDKit's results on 300 molecules.
- Python `Mol.rdkit_align`, `rdkit_best_alignment` and `rdkit_calc_rms` take
  `reference=`, for a probe that is a different molecule or a fragment. Rust:
  `rdkit_align_mol_to_ref`, `rdkit_best_rms_to_ref`, `rdkit_calc_rms_to_ref`,
  and `atoms_kept_by_remove_hydrogens`.
- [3D structures: chematic and RDKit](docs/reference/3d-rdkit.md).
- Standard InChI from a Mol block as drawn: `standard_inchi_from_mol_block` and
  `inchi_path_report` in Python, `chematic inchi FILE [--compare]` in the CLI,
  and `chematic_mol::drawing_inchi` in Rust. `parse_mol_drawing` also reads
  V3000. On the 4,188 upstream records rewritten as V3000, the InChI equals
  that of the V2000 original.

### Changed

- `rdkit_compat.RemoveHs` keeps conformers, as RDKit does. It dropped them.
- The check that patch releases keep default results covers 1,122 molecules
  instead of 20.

## [1.4.2] - 2027-01-01

### Added

- `rdkit_compat`: conformers, `EmbedMolecule`, `EmbedMultipleConfs`, `ETKDGv3`,
  MMFF optimization, `Compute2DCoords`, `ComputeGasteigerCharges`, Butina
  clustering and `Point3D`, with the same results as RDKit 2026.9.3 in the
  compared programs. Embedding needs explicit hydrogens.
- `rdkit_compat`: `GetMolFrags`, `GetPeriodicTable`, `GetSymmSSSR`,
  `CanonicalRankAtoms`, `FindMolChiralCenters`, `RemoveStereochemistry`,
  `MolFragmentToSmiles`, `GetFormalCharge`, PDB and MOL2 reading, PDB writing,
  `SaltRemover`, `EnumerateStereoisomers`, and the `rdchem`, `rdmolops` and
  `rdmolfiles` import paths.
- `python -m chematic.upgrade`: compare stored values with the installed
  version, and rebuild a fingerprint index. `upgrade.profile("1.4.0")` gives the
  calls for the old defaults.
- `Mol.canonical_tautomer_with_report()`, `fragment_parent_with_report()`,
  `charge_parent_with_report()` say whether RDKit's algorithm or the fallback
  ran; `canonical_tautomer_checked()` (Rust: `canonical_tautomer_checked`)
  raises instead of falling back.
- Rust: `chematic_mol::mol2000::parse_mol_drawing` and
  `chematic_inchi::native::standard_inchi_from_drawing` make a Standard InChI
  from a V2000 drawing as drawn, with its wedges, radicals and explicit
  valences. On 4,188 upstream V2000 records the result equals the InChI
  library's own Molfile conversion. Existing InChI functions are unchanged.
- A policy that patch releases do not change default results, checked in CI on a
  fixed set of molecules.

### Fixed

- `chematic-mcp` works with clients that start with the `initialize`
  handshake and check output schemas, such as those built on the official
  TypeScript SDK. They refused the tool list, because it declared output schemas
  that this handshake's protocol version (`2024-11-05`) does not have. The list
  no longer declares them there. The 2026-07-28 protocol is unchanged.
- A double bond in a distorted 3D structure no longer loses E/Z when the first
  substituent sticks out of the alkene plane, so the result does not depend on
  the atom order.
- A double bond in a badly distorted 3D structure is now left without E/Z when
  its substituent pairs state opposite geometries. Before, the atom order
  decided between E and Z.
- `generate_3d`: when ETKDG produces no conformer, it now retries from random
  coordinates (RDKit's `useRandomCoords`) before the DREIDING fallback, which
  does not keep stereochemistry. Large peptides no longer come out with
  inverted stereocentres. Molecules that embedded before are unchanged.

### Changed

- `fragment_single_bonds_checked` (and `replace_core_checked`, which calls it)
  finds ring bonds in one pass when there are more than 8 cuts, instead of one
  search per cut. Results and error messages are unchanged.
- `ecfp4`, `ecfp6`, their chiral and bit-info forms and `morgan_fp_counts` are
  faster on a molecule whose rings are not computed yet. Results are unchanged.
- `butina_cluster` and `maxmin_picks` parse and fingerprint in parallel, and
  Butina skips pairs whose bit counts rule them out. Results are unchanged.

## [1.4.1] - 2026-12-31

**This release changes some results for the same input.** The API is compatible
with 1.4.0, so `pip install -U` and `cargo update` pick it up; compare or
recompute stored values before you upgrade. [Upgrading](docs/reference/upgrading.md)
has the full table with the call that keeps each old result.

- **TPSA** (`tpsa`) leaves out S and P, like RDKit's default. About a quarter of
  drug-like molecules get another value, and so do the rules that use it. The
  previous value is `tpsa_including_s_and_p`.
- **Canonical tautomers and parents** (`canonical_tautomer`, `fragment_parent`,
  `charge_parent`) are RDKit's. `canonical_tautomer` is also about 20 times
  slower (0.6 ms per molecule). The previous ones are
  `native_canonical_tautomer`, `native_fragment_parent` and
  `native_charge_parent`.
- **SMARTS stereo marks** (`@`, `/`) must agree with the molecule, so a query
  that has them can find fewer matches. `use_chirality=False` ignores them again.
- **Saved fingerprint indexes** of `ecfp4`, `ecfp6`, `ecfp4_chiral`, `fcfp4` and
  `topo_path` are refused: rebuild them from the structures. Fingerprints made
  from SDF, Mol blocks or Kekulé SMILES change; those made from aromatic SMILES
  do not.
- **`rdkit_compat.MolToSmiles`** and the other `rdkit_compat` SMILES writers give
  RDKit's string, so strings stored from earlier versions differ. The previous
  spelling is `mol._mol.smiles`. The native API keeps its own spelling.
- **Python `Mol.generate_3d()`** returns ETKDG coordinates, with the stereo of
  the molecule, in about 15 ms instead of 1.4 ms. The previous method is
  `generate_3d_dreiding()`.
- **Fewer molecules are affected by** the isotope masses in `mw`, the canonical
  SMILES of partly specified dienes, and the parse error for contradictory `/`
  and `\` marks. Rust's `find_mcs*` and WASM's `standardize_smiles` have new
  defaults.

### Changed

- **`rdkit_compat` writes SMILES as RDKit does.** `MolToSmiles` with default
  options, `CanonSmiles`, `Mol.GetSmiles`, `SmilesWriter` and `TDTWriter` give
  RDKit's string instead of chematic's own spelling, and raise `ValueError` for
  a molecule RDKit's sanitization rejects. Stored strings from earlier versions
  differ; `mol._mol.smiles` is the old spelling.

- **Canonical SMILES no longer adds E/Z to an unspecified double bond.**
  `F/C=C/C=CC(/Cl)=C/Br` (middle double bond unspecified) was written as
  `C(=C/C=C/C(=C/Br)Cl)\F`, which gives it a configuration. The canonical
  string of molecules like this changes; recompute stored strings or keys made
  from them. None of 20,670 corpus molecules was affected.

- **Fingerprints and MCS perceive aromaticity first.** `ecfp4`, `ecfp6`,
  `fcfp4`, `topo_path`, `mhfp`, `layered_fp`, `erg`, `hdf`, `atom_pair`,
  `torsion`, `pattern`, `avalon`, the native path fingerprint and all
  `find_mcs*` functions give the same result for a Mol block, a Kekulé SMILES
  and an aromatic SMILES of one molecule. Before, phenol written as
  `OC1=CC=CC=C1` had other `ecfp4` bits than `Oc1ccccc1`. Fingerprints made
  from aromatic SMILES do not change; recompute those made from SDF files or
  Kekulé SMILES. Saved search indexes of `ecfp4`, `ecfp6`, `ecfp4_chiral`,
  `fcfp4` and `topo_path` are refused and must be rebuilt, because an index does
  not record how its input was written. `ecfp4` takes about 11% longer on
  aromatic SMILES (12.7 to 14.2 µs per molecule on Linux x86-64) and 2.4 times as
  long on Kekulé input (12.6 to 30.1 µs). See
  [stored fingerprints](docs/reference/fingerprint-compatibility.md).

- **`tpsa` leaves out S and P**, like RDKit's `Descriptors.TPSA(mol)`, in Rust,
  Python, WASM, the CLI and the MCP server. The value differs for about a quarter
  of drug-like molecules. Veber, Egan, BBB, Caco-2, CNS MPO, BOILED-Egg and the
  3/75 rule use the new value. `tpsa_per_atom` returns 0 for S and P. The previous
  value is `tpsa_including_s_and_p`.

- **SMARTS `@` and `/` are matched by default.** A pattern such as
  `N[C@@H](C)C(=O)O` now matches only molecules with that stereo, in Rust
  (`MatchConfig::default()`), Python, WASM, the CLI and the MCP server. Before,
  the marks were ignored, as RDKit does. Patterns without stereo marks give the
  same matches. Turn it off with `use_chirality=False` (Python),
  `{"useChirality": false}` (WASM), `--ignore-stereo` (CLI) or
  `MatchConfig::ignoring_stereo()` (Rust). `rdkit_compat`,
  `find_matches_rdkit_parity` and `--rdkit-parity` still follow RDKit.
- **Rust `find_mcs*` use RDKit's defaults**, as Python, WASM and MCP already do: a
  single bond may match an aromatic one, and bonds are maximized before atoms.
  The previous search is `find_mcs_order_exact_checked`.
- **WASM `standardize_smiles` does what Python `Mol.standardize()` does**: it keeps
  every fragment, neutralizes charges, removes explicit hydrogens and picks the
  canonical tautomer. Before, it returned the neutralized largest fragment; for
  that, call `standardize_smiles_report_json(smiles, true, true, false, false)`.
- **Python `Mol.generate_3d()` uses ETKDG**, like `bulk.generate_3d` and
  `generate_3d_etkdg`. The coordinates now have the stereo of the molecule: among
  21 drug-like molecules with stereocentres, the old ones had it for 4. It takes
  about 15 ms per molecule instead of 1.4 ms. The old method is
  `generate_3d_dreiding()`. The MCP tool `generate_3d` and WASM
  `generate_3d_coords_json` and `generate_3d_pdb` use ETKDG too; the old WASM
  coordinates are `generate_3d_dreiding_coords_json`.
- **`canonical_tautomer`, `fragment_parent` and `charge_parent` return RDKit's
  molecules** (`TautomerEnumerator.Canonicalize`, `FragmentParent` and
  `ChargeParent`), in Rust, Python and WASM. The tautomer keeps the atom order
  and merges explicit hydrogen atoms. The CLI
  columns `parent_smiles` and `tautomer_smiles` follow. As in RDKit, a
  stereocentre through which a proton can move loses its configuration in the
  canonical tautomer. `canonical_tautomer` is slower than before: about 0.6 ms
  instead of 0.03 ms per molecule on 120 molecules (Linux x86-64). The
  previous results are `native_canonical_tautomer`,
  `native_fragment_parent` and `native_charge_parent` (WASM:
  `native_fragment_parent_json`, `native_charge_parent_json`). `standardize`,
  `super_parent`, `tautomer_parent` and the tautomer modes of canonical SMILES
  keep chematic's own rules and values.
- **`mw` uses the mass of the isotope** for labelled atoms, like RDKit's
  `Descriptors.MolWt`: `[2H]O[2H]` weighs 20.03, not 18.02.
- **Contradictory `/` and `\` marks are a parse error.** `C/C(\F)=C/F` puts both
  substituents of one double-bond end on the same side; it was read as Z. The error
  is `SmilesError::ConflictingBondDirections`. Marks on a double bond that cannot
  have E/Z are read as before.
- **WASM `enumerate_stereo_isomers_json` covers the same stereo as Python and
  Rust**: also N, S and P centres and double bonds. The limit of 6 counts them too.
- `rdkit_compat` follows RDKit where it did not: `Descriptors.MolWt` (atomic
  weights), `CalcNumRings` and `CalcNumAromaticRings`, `GetRingInfo`
  (symmetrized SSSR), and the bond indices of molecules read from SMILES.

### Added

- `chematic.rdkit_compat` takes more of RDKit's arguments: `RDKFingerprint`
  and the atom-pair, torsion and RDKit generators (lengths, chirality, counts,
  bounds), `MolToSmiles(allBondsExplicit=, allHsExplicit=, rootedAtAtom=)`,
  `CanonSmiles(useChiral=)`, `MolFromSmiles(replacements=)`, `MolWt` and
  `ExactMolWt(onlyHeavy=)`, `returnDistance=` on similarities.
- Count fingerprints (`GetCountFingerprint`, `GetSparseCountFingerprint`), more
  `DataStructs` similarities and bit-vector operators, atom and bond
  properties, and more `Atom`, `Bond` and `RingInfo` queries.
- `chematic.smarts_find(..., uniquify=False)`.
- `rdkit_compat` has `Chem.inchi` (`MolToInchi`, `MolToInchiKey`,
  `MolFromInchi`), `MurckoScaffold`, `rdMolStandardize`, `BRICS`, `Recap`,
  `rdFMCS`, `AllChem.ReactionFromSmarts` and `RDLogger`, and `AllChem` offers
  the `Chem` functions. Unsupported options raise. Products and standardized
  molecules can list atoms in another order than RDKit, and FMCS SMARTS is
  spelled differently.

- **The MCP server installs without Rust.** Each GitHub Release now has
  `chematic-mcp-X.Y.Z.mcpb`, an MCP Bundle that Claude Desktop and other clients
  open directly. One file holds the server for macOS (Apple silicon and Intel),
  Windows x86-64 and Linux x86-64, and the MCP Registry entry lists it next to
  the crate. See the [server README](crates/chematic-mcp/README.md).

- `maxmin_picks(smiles, n, first=None)` takes the first pick, which skips the
  all-pairs seed scan. Rust: `maxmin_picks_from_by` and
  `butina_cluster_neighbors`.
- `maxmin_picks` and `butina_cluster` compare fingerprints in parallel in
  Python and use less memory for Butina's neighbour lists. Results are
  unchanged.
- `rdkit_compat` atoms and bonds now answer as after RDKit's sanitization:
  `GetHybridization`, `GetChiralTag`, `GetNumExplicitHs`, `GetNumImplicitHs`,
  `GetTotalValence`, `GetIsotope`, `GetAtomMapNum`, `GetNeighbors`,
  `GetBonds`, `GetBondBetweenAtoms`, `GetIsConjugated`, `GetStereo` and
  `GetStereoAtoms`. A molecule with hydrogen graph atoms raises
  `NotImplementedError` for these.
- `rdkit_compat` has `RDKFingerprint`, `MACCSkeys.GenMACCSKeys`, the atom-pair, topological-torsion and RDKit
  fingerprint generators (2048 bits, default parameters), and the other
  `DataStructs` similarities.
- `rdkit_compat`: RDKit's import paths, so that replacing `from rdkit` with
  `from chematic.rdkit_compat` is the only edit for supported programs; all 217
  `Descriptors` functions with `descList` and `CalcMolDescriptors`; the
  `Crippen`, `Lipinski`, `GraphDescriptors`, `MolSurf`, `Fragments` and `QED`
  modules; more `rdMolDescriptors` functions; `Chem.Atom(number)` for `RWMol`.
  76 programs run unchanged against RDKit in CI.
- `chematic.bulk.rdkit_ecfp4(smiles)`: RDKit-compatible ECFP4 for a list of
  SMILES as an `(N, 2048)` NumPy array, computed in parallel.
- `chematic_chem::enumerate_carbon_stereoisomers`: `enumerate_stereoisomers`
  restricted to carbon centres.
- Python `smarts_match`, `smarts_find`, `bulk.substructure_search` and
  `bulk.substructure_match` accept `use_chirality`.
- One SMILES reader for each reading of `@` at a centre with a lone pair, in
  Rust, Python and WASM. `parse_lone_pair_as_hydrogen`
  (`from_smiles_lone_pair_as_hydrogen`, `parse_smiles_lone_pair_as_hydrogen`)
  reads `[S@](=O)(C)CC` and `CC1CC[S@+]1[O-]` like Open Babel, Indigo and CDK;
  `parse_lone_pair_rdkit` (`from_smiles_lone_pair_rdkit`,
  `parse_smiles_lone_pair_rdkit`) reads them like RDKit, which stays the default.
- `chematic_perception::with_perceived_aromaticity`: a molecule with the
  aromatic flags RDKit's model adds, or the molecule itself if there are none.
- `chematic.fingerprint_spec(name, ...)`: every setting of a fingerprint, to
  store next to its bits.
- `examples/upgrade_to_1_4.py`: report the stored SA scores and canonical SMILES
  that 1.4.0 computes differently.

### Fixed

- `rdkit_compat`'s `GetSubstructMatches(SMARTS, uniquify=False)` returned one
  match per set of atoms; it now returns every one, like RDKit.
- The compatibility list counted RDKit's forwarding wrappers (`*x, **y`) as
  arguments named `y` that were missing. Counted correctly, the previous
  version took all arguments of 295 names, not 184.

- **Forked processes no longer read each other's records.** `SdfDataset`,
  `TrajectoryReader` indexing (`reader[i]`), the SMILES of a loaded fingerprint
  index and the Rust `VerifiedSnapshot` moved the file position and then read.
  Processes made by `fork` share that position, so a parallel job could get
  another record or frame without an error, or a spurious read error. In a test
  with released 1.4.0, 8 processes got a wrong SDF record in 6.5% of reads and
  4 processes a wrong TRR frame in 33%. These readers now keep their own
  position. Sequential readers and `for frame in reader` still share it, like
  Python files: open those inside each process.

- The RDKit-compatible ring count (`RingCount` and `CalcNumRings`) was too low
  for some small bridged cages, such as `C12CCC(=O)C3C1CCC(=O)C23` (3, RDKit
  gives 5).
- `normalize_groups`, `cleanup` and the RDKit parent functions no longer invert
  a chiral ring sulfoxide whose sulfur is written with one ring-closure digit,
  such as `C[C@H]1CC[S@]1=O`. The results now match RDKit's.
- WASM `enumerate_stereo_isomers_json` no longer inverts centres that are
  already specified, and no longer counts CH2 as a centre (nonane was an
  error).
- `rdkit_compat`: `Descriptors.TPSA` and `CalcTPSA` return RDKit's value, which
  leaves out S and P unless `includeSandP=True`. `MolToSmiles` honours
  `isomericSmiles`, `kekuleSmiles` and `canonical`, which it ignored.

### Performance

Results are unchanged.

- `rdkit_canonical_tautomer` and tautomer enumeration are about 1.2 times as
  fast: products that differ only in how their hydrogens are stored are written
  to SMILES once.
- Fingerprints and MCS on Kekulé or Mol block input perceive aromaticity once
  per molecule; later calls on the same molecule reuse it.
  `with_perceived_aromaticity` therefore returns `Cow::Borrowed` also when it
  adds flags; compare pointers to tell whether the input was left as it was.

- The Linux x86-64 and AArch64 wheels are built with profile-guided
  optimization. In a Linux x86-64 measurement, SMILES, ECFP4, SDF and 3D embedding
  runs took 7–19% less time.

## [1.4.0] - 2026-12-30

chematic is a cheminformatics engine with machine-checked proofs for its core
algorithms, and RDKit-compatible results by default. The proofs are about
reference models; the Rust code is tested against them, not proved itself.

- **Chemistry only.** The SDS, GHS, regulation and mixture code now lives in
  [Chemilva](docs/chemilva/README.md).
- **Same name, same value.** `Mol.sa_score` and the `rdkit_compat` Morgan
  functions had RDKit's names but other values; they now return RDKit's. The
  accurate CIP engine is the default in Rust and WASM too, as it already was in
  Python.
- **Stated proofs and limits.** Core algorithms have machine-checked proofs
  about reference models. [Formal verification](docs/reference/formal-verification.md)
  lists what is covered and what is not.

**Breaking changes: check these before upgrading from 1.3**

- **Stored SA scores and Morgan fingerprints.** `Mol.sa_score` (also in
  descriptor tables, reports and the MCP tool) and the `rdkit_compat` Morgan
  functions give new values. Recompute stored ones; do not mix them with values
  from 1.3. `Mol.ecfp4()` is unchanged, and the old score is
  `approximate_sa_score`.
- **Stored canonical SMILES.** The strings of some molecules with a chiral S,
  Se, P or As centre change. Recompute stored strings, and keys made from them,
  before comparing. Old strings still read as the same molecule.
- **R/S and E/Z labels** from the default Rust and WASM functions can change.
- **Predicted NMR shifts** come from a new model.
- **Rust `match` on a chematic error enum** needs a `_ =>` arm.
- **Removed.** The SDS, GHS, regulation and mixture entry points, and several
  deprecated APIs.

The sections below list every change; [Upgrading](docs/reference/upgrading.md)
shows the replacements.

### Added

- `approximate_sa_score` (Rust, WASM and the Python `Mol.approximate_sa_score`
  property): the new name of chematic's own SA score approximation, with the
  same values. See [Which Python 3D method to use](docs/reference/python-3d-methods.md)
  for the 3D methods.
- [103 RDKit and chematic examples side by side](docs/reference/rdkit-examples.md),
  run against RDKit 2026.9.3 in CI, and a generated list of what
  `chematic.rdkit_compat` covers of the
  [RDKit API](docs/reference/rdkit-compat-api.md).
- Python wheels for CPython 3.15 on Linux (x86-64, AArch64, RISC-V), macOS
  (Intel and Apple silicon) and Windows.
- Chemilva 0.1.0: the SDS, GHS, regulation and mixture code as
  independent `chemilva-*` crates, a `chemilva` command and Python package, and
  per-area SDS diagnostics. It is now developed in
  [kent-tokyo/chemilva](https://github.com/kent-tokyo/chemilva).
- Experimental AnTT proofs (Rattle's proof checker) of the fingerprint bit
  vectors, Tanimoto / Dice, SMILES ring-label and graph-building models, with
  differential tests against `chematic-fp`, the parser's `OpenRings` and
  `MoleculeBuilder`. See [formal/rattle](formal/rattle/README.md).

### Changed

- Faster operations over sets of coordinates or molecules, with unchanged
  outputs. Measured on one Linux x86-64 host: radial distribution functions
  and periodic contacts or nearest neighbours (1.2–24x, depending on the cell
  and cutoff), crystal neighbour search (3–13x), radius graphs, spatial
  contacts and nearest atoms (1.5–18x), MaxMin and Butina selection from
  Python (about 1.8–4x for 3,000 molecules), symmetry-aware conformer
  clustering when duplicates exist (about 1.8x), `diff_molecules` (1.6x) and
  SMARTS mismatch explanations (1.4–1.9x for larger queries).
- NMR shifts come from a new model (`chematic-additive-nmrexp-4`, fitted to
  twice as much of NMRexp), so predicted values change. On the reported half of
  nmrshiftdb2 the mean error went from 2.82 to 2.75 ppm for 13C and from 0.259
  to 0.257 ppm for 1H
  ([record](validation/results/nmr_shift_model-nmrexp-4.json)); over 13 common
  solvents the 13C mean error went from 1.93 to 1.50 ppm.
- Reading SDF files with 2D coordinates runs about 15% faster, with unchanged
  outputs.
- The Python wheels use mimalloc 3.7.3. Peak memory was 4–10% lower in a small
  Linux measurement, with the same speed.
- **Breaking:** Python `Mol.sa_score`, `descriptors()["sa_score"]`, bulk descriptor columns,
  reports and the MCP `sa_score` tool now return RDKit's SA score (the
  approximation is `approximate_sa_score`). An unscoreable molecule raises
  `ValueError` for the property and gives NaN in dictionaries and columns.
- **Breaking:** `rdkit_compat.GetMorganFingerprintAsBitVect` / `GetMorganGenerator` return
  RDKit's bit positions (radius 0-3, nBits 128-2048 as powers of two). Feature
  Morgan (`useFeatures`) and `useChirality` are supported; `bitInfo` with
  `useFeatures` is not.
- **Breaking:** Rust `assign_cip` returns the accurate engine's `CipModeAssignment`;
  `assign_ez_bonds` and WASM `assign_cip_json` / `cip_assignments_json` use the
  accurate engine. The previous engine remains as `assign_cip_legacy` and
  `cip_assignments_legacy_json`. Approximate InChI keeps the previous engine,
  so its identifiers do not change.
- **Breaking:** All public error enums are `#[non_exhaustive]`: a `match` on them from
  another crate needs a `_ =>` arm. Option structs are unchanged.

### Deprecated

- Python `Mol.conformer_ensemble`,
  `etkdg_embed_multiple_confs_mixed_checked_diagnostics` and
  `..._with_fallback` emit `DeprecationWarning`. Results are unchanged.

### Removed

- **Breaking:** the SDS, GHS, regulation and mixture entry points, which moved
  to [Chemilva](docs/chemilva/README.md): the `chematic-sds`, `chematic-ghs` and
  `chematic-regulatory` crates, the `sds`, `ghs` and `regulatory` features of
  `chematic` and `chematic-wasm`, the Python modules `chematic.sds`, `.ghs` and
  `.regulatory`, and the `sds`, `ghs`, `regulatory` and `mixture` commands.
- **Breaking:** Rust `sa_score` / `sa_score_with_bundle` (use `approximate_sa_score`, or
  `rdkit_sa_score` for RDKit's value), WASM `sa_score` (use
  `approximate_sa_score`; the WASM descriptor JSON key `saScore` is now
  `approximateSaScore`), `chematic_core::total_hcount`, `Chirality::is_allene`,
  `chematic_3d::generate_and_minimize_uff`, and the no-op `compress-patterns`
  feature of `chematic-chem`.
- **Breaking:** Python `Mol.cip_stereo(mode="legacy")` raises `ValueError`.

### Fixed

- Canonical SMILES had two spellings, since 1.3.14, for some molecules with
  exocyclic E/Z double bonds on a small ring that also has a ring double bond,
  such as `C/C=C/C(C)=C1C=C/C(=C/C)C/1`. The structure was never changed, only
  its spelling. **Stored strings:** the canonical SMILES of some of these
  molecules, including cyanine dyes, changes. In 55,000 benchmark molecules,
  5 strings changed.
- Canonical SMILES no longer starts a fragment at a stereocentre with a lone
  pair, for example `[S@](=O)(c1ccccc1)C`. chematic and RDKit read such a string
  one way, Open Babel, CDK and Indigo as the mirror image. Reading SMILES is
  unchanged. **Stored strings:** the canonical SMILES of the affected sulfoxides,
  sulfinamides, sulfonium salts, phosphines and similar molecules changes, so
  recompute stored strings, and keys or hashes made from them, before comparing
  them with new output. Old strings still read as the same molecule in chematic.
  In 39,999 benchmark molecules, 2 strings changed.
- Chiral SMARTS atoms with three written neighbours now read the omitted fourth
  ligand where the atom itself is written, whether or not the atom has an H
  term. `[C@](C)(O)N`, `[C@h](C)(O)N` and `[C@,Si@H](C)(O)N` match
  `[C@H](C)(O)N` instead of its mirror image. Only query atoms with no
  preceding atom are affected. RDKit reads these three the other way;
  `find_matches_rdkit_parity` keeps RDKit's reading.

## [1.3.17] - 2026-12-28

A stabilization release. It fixes a crash in forked macOS processes that read
SDF files, keeps the bundled regulatory data usable after its retrieval date,
and adds the missing license files to the packages.

### Fixed

- macOS: a process forked after `chematic` had read an SDF file in the parent,
  or in the middle of a read, no longer crashes with SIGTRAP when it reads
  (a regression in 1.3.16).
- `chematic-sds`: a composition declared complete with no components now fails
  validation (`empty_composition`) in Rust, Python, CLI and WASM. An empty
  partial composition stays a review warning.
- Regulatory list screening no longer stops the day after the bundled data was
  retrieved. A later date is answered from the newest edition and marked
  `outside_snapshot_period`; mixture rules are calculated and marked
  `outside_verified_rule_period`, without an `applicable` or `not_applicable`
  conclusion.
- The Python wheels, source distribution and npm packages include the license
  texts and third-party notices.

### Added

- `fingerprint_version` (Python and Rust) returns the version of the bits a
  fingerprint produces, to store next to saved fingerprints. See
  [the compatibility guide](docs/reference/fingerprint-compatibility.md).

## [1.3.16] - 2026-12-27

Offline regulatory list screening, source-attributed GHS data and structured SDS
validation are now available alongside additional conversion formats and
chemistry fixes. Stored fingerprints affected by the algorithm changes below
must be rebuilt. Regulatory matches support review; they do not establish legal
compliance or generate safety advice.

### Added

- Dated EU REACH/CLP, US TSCA, China IECSC and Korea inventory screening
  adapters for explicitly acquired local catalogs, with source editions,
  effective intervals and usage terms retained. Missing inventory records
  never establish non-applicability; foreign databases are not redistributed.

- Explicit local EPA TSCA, Korean K-REACH, Chinese IECSC and EU REACH/CLP
  source adapters with exact EC/CLP-index/KE/accession/serial identifier lookup
  through Rust, Python, CLI and opt-in WASM. Preserve confidential identities,
  deletion/inactive flags, shared legal conditions, terms and edition bounds.

- Sourced mixture rule evaluation with exact concentration boundaries, explicit
  derivative/group scope and equivalent-mass factors, four applicability states,
  649 dated e-Gov PRTR/SDS product rules, and Python/CLI/opt-in WASM APIs.

- `chematic-sds`: structured sixteen-section JSON, source/identity/composition/
  GHS consistency reports, measured/calculated/predicted/missing property states,
  Python/CLI and opt-in WASM bindings. No automatic safety advice or legal approval.

- `chematic-ghs`, Python `chematic.ghs`, CLI `chematic ghs` and opt-in WASM
  GHS/regulatory JSON exports. Published NITE classifications retain raw
  qualifiers, non-classification reasons and source-attributed label evidence;
  no H/P codes or hazards are inferred from categories or structures. Explicit
  acquisition and offline import tools can extend the dated source catalog.

- Versioned regulatory registry screening for Japanese ISHL label/SDS lists,
  PDSCL statutory/designation-order lists and CSCL class I/II specified lists.
  Official archives retain effective intervals, enacted future threshold
  changes, legal group child rows and exclusions. Python `regulatory.screen`
  and CLI `regulatory --law` share the Rust index; the original 化管法 API is
  preserved. See the [regulatory source scope](crates/chematic-regulatory/README.md#additional-japanese-regimes-version-2).

- Offline Japanese 化管法 list screening with `chematic-regulatory`, the
  optional Rust facade feature `regulatory`, Python `chematic.regulatory`
  and `chematic regulatory`. The versioned NITE snapshot retains source
  rows, all designation associations and conditions; matches need review,
  and missing records never imply non-applicability. See the
  [scope and update procedure](crates/chematic-regulatory/README.md).

- Conversion hub formats `extxyz` (ASE extended XYZ), `gen` (DFTB+), `cell`
  (CASTEP), `pwi` (Quantum ESPRESSO `pw.x` input), `cp2k` (CP2K input) and
  `fdf` (SIESTA), each read and written.
- Conversion hub readers `xdatcar`, `outcar` and `vasprun` (VASP), `aimsout`
  (FHI-aims output) and `cp2kout` (CP2K output), with every geometry
  available through all frames.
- Conversion hub formats `mae` (Schrödinger Maestro), `rdjson` (RDKit JSON /
  CommonChem) and `selfies` (SELFIES 2.2), each read and written.
- Conversion hub formats `bcif` (BinaryCIF, read), `crd` (CHARMM CARD
  coordinates, read and written) and `lammpstrj` (LAMMPS dump, read).

### Fixed

- `brics_fragments` keeps R/S and E/Z, `scaffold_network` leaves no radicals,
  keeps R/S and no longer depends on the atom order to choose a ring,
  `functional_groups` uses the true ring set, and
  `recap_breakable_bond_count` counts bonds that carry an `/` or `\` mark (#2578).
- `layered_fp`, `mhfp`, `ecfp4_chiral`, the BCUT values of `descriptors` and
  the ErG fingerprint no longer depend on the order the atoms are written in
  (#2573).
- Reading a 3D SDF with explicit hydrogens no longer hangs on long symmetric
  molecules: wedges on bonds away from any double bond no longer keep the tag
  of a CH2 group.
- Python: forking while another thread reads an SDF file no longer leaves the
  child with a count of batches nothing will finish, which made a `fork` in
  that child wait forever; dropping an inherited iterator no longer waits
  either. `resolve(provider="pubchem")` works in a child forked while another
  thread was waiting for its request slot.
- `convert --checked` no longer splits an SDF record at a `$$$$` that is
  indented or followed by spaces inside a data value.
- Reading SDF through the format hub keeps a record's query conditions with
  that record when the file has empty records.
- `predict_pka` no longer reports nitro or sulfonamide nitrogens as basic
  amines; a primary sulfonamide is reported as a weak acid (#2553).
- A dashed line (`Display="Dash"`) in CDXML is read as a plain bond, not as a
  hashed wedge (#2550).
- `neutralize_charges` and `standardize` keep the anions that balance a cation
  which stays charged, so salts and betaines no longer come out with a net
  charge, and tautomer canonicalization no longer turns a nitro group into its
  aci form (#2531).
- `enumerate_stereoisomers` also covers unspecified phosphorus, sulfur and
  nitrogen centres and double bonds, matching RDKit's isomers on 2,981
  molecules (#2534).
- IUPAC names with R/S or E/Z descriptors in substituents now read back to the
  input; a lone descriptor without a locant is only written when no other
  stereocentre is left open (#2518).
- A wedge on an atom with two identical end atoms, such as an isopropyl CH, no
  longer assigns chirality (#2518).

### Changed

- The values of `layered_fp`, `mhfp`, `ecfp4_chiral`, ErG and BCUT differ from
  earlier releases, so stored fingerprints of these kinds must be rebuilt.
  `mhfp` no longer encodes stereochemistry. Chiral ECFP4 index snapshots carry
  a new algorithm epoch and old ones are refused; other profiles load as before.
- RDKit-compatible MHFP/SECFP fingerprints, `rdkit_descriptors` and BertzCT /
  BalabanJ run faster, with unchanged outputs.
- Pharmacophore features and fingerprints, stereo names (`iupac_name_stereo`)
  and RDKit-compatible atom ranking of large molecules (over 256 atoms) run
  faster, with unchanged outputs.
- BRICS and RECAP decomposition of large molecules runs 2 to 4 times faster,
  with unchanged outputs.
- Reading SDF files with 3D coordinates skips the full RDKit-compatible stereo
  perception where the substituents alone decide a stereocentre. The output
  does not change.
- `iter_sdf_checked` parses records ahead on several threads, as `iter_sdf`
  does; both read larger batches.
- `rdkit_descriptors`, RDKit-compatible 2D coordinates and NMR shift
  prediction run faster, with unchanged outputs.
- SDF files with 3D coordinates read faster: stereo passes that cannot change
  the result are skipped.
- The Python package uses the mimalloc allocator, and its SDF readers parse the
  next batch of records while the current one is handed out. `os.fork` waits for
  that parsing to finish.
- NMR shifts come from a new model (`chematic-additive-nmrexp-3`), so predicted
  values differ. On nmrshiftdb2 spectra not used for fitting the mean error fell
  from 3.99 to 2.82 ppm for 13C and from 0.296 to 0.259 ppm for 1H; for carbons
  in heteroaromatic rings from 6.11 to 3.57 ppm
  ([record](validation/results/nmr_shift_overlap-nmrexp-3.json)). The model
  tables grow from 42 KB to 283 KB.
- `predict_h1_splitting` reports a doublet for a hydrogen whose only coupling
  partner is one meta hydrogen (`rule-based-first-order-2`).
- `descriptors()` and RDKit-compatible tautomer canonicalization and
  enumeration run faster, with unchanged outputs.

### Added

- PyPI wheels for Linux riscv64 (CPython 3.12 to 3.14, glibc 2.31 or later),
  cross-compiled and tested under QEMU emulation at release time.
- `chematic-inchi`: building with `CHEMATIC_INCHI_SYSTEM_LIB=1` links the system
  InChI library instead of compiling the vendored 1.07.5 sources (#2557).
- `bulk.ecfp4`, `bulk.maccs`, `bulk.descriptors` and `descriptors_df` take
  `keep_invalid=True` to return one row per input SMILES, so features stay
  aligned with a target column. By default invalid SMILES are still dropped.
- Python: `chematic.resolve(name, provider="local")` reads English names,
  trivial names such as `aspirin` and `acetaminophen` included, from a built-in
  offline dictionary (Wikidata, CC0). Japanese, Chinese and Korean names still
  need `chematic[names]`. `from_iupac_name` does not consult the dictionary;
  its error points to it for names the dictionary knows.

### Fixed

- SMILES reads a dot inside a branch (`C(C.O)C`). The RDKit-compatible reader
  accepts a doubled backslash and `%(n)` ring labels, and rejects a bond symbol
  before a branch (`CC=(O)C`).
- SMARTS: `[Nh1]` is a nitrogen with one implicit hydrogen, and `[!13C]`
  negates the isotope and the element as one unit, as in RDKit.
- `delete_substructs` and `replace_substructs` no longer leave a stereocentre
  that lost a neighbour as a radical such as `[CH]`.
- RDKit-compatible reactions give a stereocentre that the product template
  creates RDKit's configuration when the template atom has a bracket `H` and
  fewer than three neighbours.
- Coordinates without hydrogen atoms get their multiple bonds from ring
  planarity, atom planarity and bond lengths: five-membered aromatic rings,
  amides and anilines now read correctly from hydrogen-free PDB files.
  Hydrogen-free XYZ and similar files read with implicit hydrogens instead of
  as radicals.
- Names with a fused `dibenzo...` ring inside a substituent
  (`dibenzofuran-3-ylsulfonylamino`) no longer read as two separate rings.
- `name_to_mol` refuses a mixture with an uncharged metal beside other
  components, whose charges the name may leave out. `name_to_mol_report` still
  reads it, with a warning.
- alc, bgf, hin, gpr, mmd, pcm and crk files: a file with no hydrogen atom
  no longer reads as radicals, and nitro, carboxylate, onium and ion charges
  come back. Their drawings keep E/Z.
- ChemDoodle JSON now writes molecules with aromatic rings and reads E/Z from
  a drawing.
- CJSON states the hydrogens of silicon and similar atoms and reads E/Z from a
  2D drawing.
- XYZ, CIF, GJF and other coordinate formats keep the stereocentres of cages
  and pseudoasymmetric centres, as the molfile reader does.
- Removing hydrogens no longer flips the E/Z of a double bond read from a
  molfile whose marker sat on a hydrogen next to a wedge. This changed SMILES,
  SDF, MRV, KET and CDXML output of some 3D molfiles with every hydrogen.
- InChI from a molecule read from a file no longer counts the lone pair of a
  three-coordinate nitrogen or phosphorus stereocentre as a hydrogen.
- KET and CJSON files with 3D coordinates now keep the stereochemistry the
  coordinates show. A KET double bond marked "either" keeps no E/Z.
- `chematic validate --resume` checks that the input, the options and the
  output paths are those of the checkpoint, and that no output is shorter than
  the checkpoint says. Before, it resumed anyway: it could cut a file named by
  a different output path, or pad an output with zero bytes. Checkpoints
  written by earlier versions are refused.
- `validate` and `convert --checked` sync their outputs to disk before writing
  a checkpoint.
- Python: a process forked while another thread was setting up the SDF readers'
  thread pool no longer hangs on its first read; it reads on one thread.

## [1.3.15] - 2026-12-26

Reads and writes many more chemical names, reads SMILES the way RDKit does,
opens trajectories in an ASE-like way, and fixes stereochemistry that was lost
or mirrored in file round trips. Note these differences from 1.3.14:

- Python `SDMolSupplier` reads stereochemistry from wedge bonds and 3D
  coordinates by default. Pass `perceiveStereo=False` for the earlier read.
- 2D coordinates and MOL blocks follow RDKit 2026.09.3, so many of them change.
- Rust builds with `default-features = false` that save or scan fingerprint
  indexes on disk have to add the `fp-snapshot` feature (`snapshot` in
  `chematic-fp`).
- Predicted NMR shifts and some ring counts, `tpsa` of nitro groups written
  `N(=O)=O`, InChI reading and stereochemistry read from MOL and CDXML files
  differ where the entries below say so.

### Added

- `chematic.ase_io` reads and writes extxyz, ASE `.traj` and POSCAR files as
  numpy arrays with `ase.io`-style `read`/`iread`/`write`; ASE is optional. See
  [ASE-style reading and writing](docs/reference/ase-io.md).
- Rust: `ExtxyzArrayReader`, `ExtxyzBlockReader` and `parse_extxyz_arrays` read
  extxyz by column.
- `name_to_mol_report` returns a structure with warnings for names that
  `name_to_mol` refuses (a position left open, a stereodescriptor left out, or
  an unstated ratio of components).
- In a `;` mixture, neutral group 1 and 2 metals take the charge that balances
  the anions (`potassium;phenolate`), and a mixture left with a net charge is
  no longer read without a warning.
- `name_to_mol` reads many more names with locants that it refused as
  ambiguous or for a descriptor's locant, using OPSIN's rules. A descriptor
  without a locant that the structure leaves open is still refused.
- `parse_name` and `name_to_mol` also read names by a Rust port of OPSIN
  2.10.0 (MIT, notice included) when the systematic reader cannot, including
  mixtures written with `;`. A name with a warning is refused, as is one the
  systematic reader reports as ambiguous. Some spellings that were refused as
  having two readings (`O-phenylphenol`) are now read as OPSIN reads them. Names longer than 1000 bytes are refused.
- `iupac::name` names many more molecules: ring systems with prefixes and one
  kind of suffix, and chains with ring or branched substituents. Each name is
  read back with `name_to_mol` and returned only when it gives the input
  structure. On 5,000 drug-like molecules the share with a name rose from 4%
  to 48%; the names are not always the preferred IUPAC name (#2484).
- `name_to_mol` reads functional class names (halides, ketones, sulfoxides,
  anhydrides, amines, phosphines, silyl groups, boronic acids, hydroxides and
  several esters). A name with two readings is refused (#2463).
- `parse_rdkit_smiles` (Rust), `from_smiles_rdkit` (Python) and
  `parse_smiles_rdkit` (JavaScript) read a SMILES string the way
  `Chem.MolFromSmiles` does: hydrogens written as atoms removed, aromaticity
  perceived, meaningless stereo marks dropped. SMARTS matches and canonical
  SMILES from them compare directly with RDKit's. The default readers are
  unchanged.
- `name_to_mol` reads heteroaromatic, fused and substituted heterocycle
  names, with indicated hydrogen and `hydro` prefixes. A name that fits more
  than one tautomer is refused (#2463).
- `predict_h1_splitting` (Rust, Python, WASM): rule-based first-order 1H
  multiplicities and J ranges for each signal. Signals it cannot call are
  `m`; measured agreement is in `docs/reference/nmr-splitting.md` (#2464).
- CDXML and CDX read and write element lists (`ElementList`, `NOT` included),
  the generic group `G` and hydrogen bonds, which were refused or lost before.
  Rust has `ElementList`, `QueryLabel` and `Molecule::query_label`; WASM has
  `query_label_json`. MOL output still writes these atoms as `*` (#2462).
- `chematic-names-en`, an offline table of English compound names, trivial
  names included, from Wikidata (CC0), behind the `en-names` feature of
  `chematic-resolver` (`Dictionary::english()`). The name parser does not use
  it (#2463).

### Changed

- `chematic.ase_io` reads `.traj` and extxyz files faster.
- Python `iter_sdf`, `iter_sdf_batched` and `SDMolSupplier` parse records ahead
  on several threads and still return them in file order. `RAYON_NUM_THREADS=1`
  keeps parsing on one thread.
- Stereo perception from 3D SD files is faster on one thread. Results are
  unchanged.
- Reading 3D SD files with stereo perception is faster: branches of CH2 and CH3
  groups are no longer compared when looking for stereocenters. Results are
  unchanged.
- Extended XYZ parsing does fewer allocations per atom.
- Saving and scanning fingerprint indexes on disk is now an optional feature,
  on by default: `snapshot` in `chematic-fp` and `fp-snapshot` in `chematic`.
  With `default-features = false`, `sha2` is no longer a dependency, so it cannot
  be duplicated next to another `sha2` version. A build that already uses
  `default-features = false` and calls these functions has to add the feature.
- Isotope distributions are about 1.7 times faster and RDKit-compatible tautomer
  canonicalization needs about 10% fewer instructions, with identical results.
- MAP4 fingerprints are about twice as fast, using AVX2 on x86-64 CPUs that have
  it (through `fearless_simd`, without `unsafe`). Conformer ensembles and 3D
  embedding need about 8-11% fewer instructions. Results are bit-identical.
- Best and in-place RMSD over symmetric atom maps (`rdkit_best_rms`,
  `rdkit_calc_rms`, the all-conformer variants) and O3A correspondence search
  are faster, with bit-identical results.
- `rdkit_2d_coords` and the 2D MOL block writers now lay molecules out as
  RDKit 2026.09.3 does (previously 2026.03.1), so coordinates of many ring
  systems and branched chains change, and wedges in bridged ring systems
  move to inner bonds.
- Faster 3D embedding and MMFF94 minimization with identical coordinates:
  `compact_conformer_ensemble` and `generate_3d_etkdg` run about 26% fewer
  instructions, ETKDG embedding about 21% fewer and the all-in-one v4 embed
  about 11% fewer, on the measured drug-like set.
- ETKDG embedding, the RDKit-compatible canonical tautomer and tautomer
  enumeration, `descriptors()` and `rdkit_descriptors` are faster. Outputs are
  unchanged.
- `descriptors`, `bulk.descriptors`, `rdkit_descriptors`, `logd_profile`,
  `iupac_name`, `rdkit_mhfp`, `run_reactants` and `retro_disconnect` are
  faster. Outputs are unchanged.
- `standardize`, `canonical_tautomer`, `enumerate_tautomers`, the
  RDKit-compatible tautomer functions and `rdkit_descriptors` are faster.
  Outputs are unchanged.
- Reading a 3D MOL/SDF record with explicit hydrogens does less work, with
  the same result.
- Canonical SMILES is written as fast as in 1.3.13 again (1.3.14 was about
  12% slower), with the same strings.
- Writing Z-matrix formats (`fh`, `gzmat`, `mopin`), `pointcloud` and
  charge-reading input decks is faster for large structures, with the same
  output.
- `predict_nmr_shifts` gives different, on average closer, values: the model
  (`chematic-additive-nmrexp-2`) was refitted with more assignment rounds and,
  for 1H, on records with merged multiplets too. The mean error on nmrshiftdb2
  goes from 4.43 to 3.99 ppm for 13C and from 0.307 to 0.296 ppm for 1H.

### Fixed

- InChI and InChIKey of a 3D structure without hydrogen atoms (MOL, SDF, MRV,
  CML and other files with 3D coordinates) could give a stereocentre the wrong
  parity, also in 1.3.14. Affected: `convert` to `inchi`, `inchikey` or
  `rinchi` (Rust, Python, JavaScript, CLI) and Rust
  `standard_inchi_with_positions`. `standard_inchi` of a molecule, which takes
  no coordinates, was not affected. Recompute identifiers made this way.
- MOL files with three-coordinate S, Se, P or As in a ring (ring sulfinates,
  sulfonium, selenoxide) write the same configuration as RDKit; some were
  mirrored.
- The InChI reader removes `/p` protons from the most acidic sites, protonates
  alkylamines first, keeps a sulfonimide anion on nitrogen and reads isotopic
  stereo.
- Python `SDMolSupplier` no longer drops stereochemistry that an SD file states
  by wedge bonds or 3D coordinates. It now reads it as `iter_sdf`,
  `ForwardSDMolSupplier` and RDKit do. `perceiveStereo=False` keeps the earlier
  graph-only read, which is faster.
- `canonical_smiles` and `write` no longer mirror a sulfoxide or selenoxide
  centre that is read from a MOL file (lone pair recorded last) and written as
  the first atom of the SMILES.
- `rdkit_mol_block_2d` writes molecules whose unspecified double bond cannot
  have E/Z (terminal, cumulated or equal ligands) instead of refusing them.
- MMFF94 gives the hydrogen on a sulfoximine nitrogen type 28, as RDKit does.
- `rdkit_smiles` orients the two bridgeheads of bicyclo[1.1.1]pentane together,
  and `rdkit_smarts` keeps ring-stereo links, as RDKit 2026.09.3 does.
- Ring counts that depend on the ring list (aliphatic, saturated, heterocycle
  and bridgehead counts, ErG) use the relevant cycles for bridged systems, as
  RDKit 2026.09.3 does.
- Molecules read by `from_smiles_rdkit` (`parse_rdkit_smiles`) or
  `rdkit_parsed` keep implicit hydrogens implicit, so an edit that removes a
  neighbour gives the hydrogen back: the Murcko scaffold of `CC=C1CCCCC1` is
  `C=C1CCCCC1`, not `[CH]=C1CCCCC1`, and `rdkit_mol_block_2d` writes the same
  valence fields as for a molecule read by `from_smiles`.
- `cleanup` no longer raises the charge of an already charged metal when it
  cuts a bond (`CC(=O)O[K+]` gave `[K+2]`), and recombines 1,3-separated
  charges such as `C[N+](C)=C[S-]` as RDKit does.
- The MCP Streamable HTTP server closes a connection it cannot start a thread
  for, instead of stopping.
- `parse_inchi` restores boron complexes with a charge-separated `B-`/`N+`
  pair (BF2 dyes, carbene boranes), which failed with "could not restore bond
  orders".
- `write_mrv` (`to_mrv_block` in Python) lays the molecule out when it has no
  coordinates, so its stereochemistry is no longer lost.
- Converting a MOL file with a crowded stereocentre to MRV, CDXML or KET no
  longer drops that centre; the source file's wedge is kept when no other
  wedge expresses it.
- MOL/SDF (V2000 and V3000) and MRV output state the valence of anions that
  RDKit would otherwise read with an extra hydrogen (`[P-]F5`, `[Sb-]F5`,
  `[Cs-]`).
- NMR shift predictions state a wider uncertainty for heteroaromatic carbons
  and their hydrogens (13C x1.48, 1H x2.0). The share of measured shifts inside
  it rose from 64% and 56% to 80% and 79%.
- A molecule read from a MOL or CDXML file whose wedge ends on a double-bond
  atom no longer comes out of canonical SMILES, `rdkit_smiles` or CDXML
  conversion with E and Z swapped, or with the double-bond stereo dropped. The
  wedge was read as a second `/` or `\` marker.
- `tpsa` gives a nitro group written `N(=O)=O` the same value as
  `[N+](=O)[O-]` (#2483).
- `standard_inchi_with_positions` gives no parity to a double bond declared
  unspecified (#2482).
- `apply_local_parity_from_wedges` no longer assigns a configuration to the
  atom at a wedge's wide end when the narrow end is itself a stereocentre; the
  CDXML and MRV readers follow (#2481).
- 2D layout keeps declared E/Z where an explicit hydrogen lay on the double-bond
  line or on the other substituent's side.
- `enumerate_stereoisomers` treats a methyl group written with explicit
  hydrogens like an implicit one. Molecules with explicit hydrogens could
  return no isomers because carbons carrying two such methyls counted against
  the limit of six centers.
- The pure-Rust `parse_inchi` reads more InChIs back into a structure that
  writes the same InChI: E/Z next to a hydrogen or a radical (the hydrogen is
  written out, as in `[H]/N=C/C`), `/q` with `/p` zwitterions such as
  `[NH3+]CC[O-]`, and noble-gas, triiodide and high-charge metal compounds.

### Documentation

- `are_identical` and `mol_hash` compare `Mol.smiles`, which keeps the aromatic
  or Kekulé form that was read. The `are_identical` example that said otherwise
  is corrected, and the quickstart now says which keys deduplicate compounds.

## [1.3.14] - 2026-12-24

Reads English systematic names, estimates 1H and 13C NMR shifts, reports 3D
and MMFF94 failures from Python and WASM, and keeps more stereochemistry,
hydrogens and bond types through file round trips. Note the entries under
Changed: some InChIKeys and canonical SMILES differ from 1.3.13, and
fingerprint snapshots saved by Python 1.3.14 cannot be opened by 1.3.13 or
earlier.

### Added

- Python and WASM `embed_smiles_checked`, a MMFF94 optimization report
  (`minimize_mmff94_report`: converged, not converged, unavailable, invalid
  input) and `generate_3d_etkdg_report`, which says when ETKDG fell back to
  DREIDING. Rust: `minimize_mmff94_report`, `embed_or_dreiding` and
  `embed_smiles_checked_with_rejections`, which counts rejected conformers by
  reason.
- `CHFPIDX3`, a smaller fingerprint snapshot encoding
  (`write_compact_snapshot` on both prepared indexes).
- Offline 1H and 13C NMR shift estimates with an uncertainty per signal:
  `chematic_chem::predict_nmr_shifts`, also as WASM and Python
  `predict_nmr_shifts` (#2457). The model is additive, fitted to NMRexp
  (CC BY 4.0). On nmrshiftdb2 spectra it was not fitted to, the mean error is
  4.4 ppm for 13C and 0.31 ppm for 1H (hydrogens on carbon only).
  Surroundings it has not seen are reported as unsupported.
- Offline reading of English systematic names into structures:
  `chematic_iupac::parse_name` (constitution) and `chematic_chem::name_to_mol`
  (with R/S and E/Z), also as WASM `name_to_mol`, Python
  `chematic.from_iupac_name`, CLI `chematic parse-name` and MCP
  `parse_iupac_name`. Covers chains and rings, benzene derivatives, common
  functional groups, esters, ethers and 1:1 salts; fused rings and substituted
  heterocycles are not read. Unsupported or ambiguous names are errors, never
  guesses (#2458).
- The IUPAC name generator now writes the amine or thiol locant on chains of
  three or more carbons (`propane-1-thiol`, `N-methylpropan-1-amine`).

### Changed

- **Changes InChIKeys and canonical SMILES** of charge-separated sulfoxides
  (`[S+]([O-])`) written with an atom before the sulfur and one ring-closure
  digit on it (`CC1COCC[S@+]1[O-]`), or with the sulfur first and no such
  digit (`[S@+]([O-])(C)CC`). Both now read as RDKit reads them; Open Babel and
  OpenSMILES give the other configuration for the first form.
- SMARTS searches with a visit budget (`max_visit_budget`, used by the PAINS
  and Brenk filters and by the feature fingerprints) try the same candidate
  atoms as unbounded searches instead of every atom of the molecule. Large
  molecules are much faster (999 atoms: `pains_passes` 1.2 s to 2 ms on the
  development host). A search that used to stop with `BudgetExhausted` can now
  end as `Found` or `NotFound`, and a truncated match list can contain more
  matches; `Found` and `NotFound` results do not change (#2448).
- Bond-count MCS searches (the Python, WASM and MCP default) skip ties that
  cannot win and are faster. Results are unchanged when a search finishes; a
  search that used to stop at its node or time limit can now finish, or return
  a different (not smaller) partial match.
- RDKit-compatible SMILES of molecules written with explicit hydrogens (3D
  SDF files) takes about 15% fewer instructions; hydrogen removal no longer
  rebuilds every bond list. Outputs are unchanged.
- **Python `save_snapshot` writes a new format** (`CHPYIDX4` with `CHFPIDX3`
  fingerprints) that chematic 1.3.13 and earlier cannot open. Files written by
  earlier versions still load. `portable=False` still writes `CHPYIDX1`.
- Population-sorted and Python prepared indexes use less memory per entry.
- Canonical SMILES, canonical tautomers and `standardize` are much faster on inputs with many copies of a molecule: symmetry is proved within the two components involved. Outputs do not change (#2456).
- Ring perception (`all_ring_list`, and with it spiro and bridgehead counts,
  `ring_bundle` and `sa_score`) is much faster on inputs with many
  disconnected ring systems (440 atoms: 627 ms to 0.2 ms on the development
  host). Outputs are unchanged (#2455).
- `retro_disconnect` stops as soon as `max_results` is reached instead of
  running the remaining templates and discarding their results (ChEMBL 4,999:
  mean 1.40 ms to 0.96 ms, worst 63 ms to 22 ms on the development host).
  Outputs are unchanged.
- `enumerate_tautomers` is faster on large molecules with drawn stereo bonds:
  the canonical writer decides once per bond whether a wedge is printed, not
  once per written E/Z candidate (8 slowest of 150 long ChEMBL/NCI molecules:
  mean 967 ms to 521 ms on the development host). Outputs are unchanged.
- `minimize_uff` and the DREIDING bridge differentiate only an atom's own
  terms, so large molecules minimize far faster (198 atoms: 128 s to 0.2 s)
  (#2478). Results can differ from 1.3.13 on molecules whose minimization is
  sensitive to rounding.

### Fixed

- File round trips that lost or changed structure:
  - MRV and KET no longer add stereo to ring sulfoxides, and CML no longer
    inverts ring lone-pair centres (`C[P@]1...`, quinine's bridgehead N).
  - A wavy bond in MOL V2000 or KET leaves the adjacent double bond
    unspecified.
  - Alkene ends whose substituents differ only in charge or hydrogen count
    keep E/Z when read from coordinates.
  - Sulfilimines and sulfur ylides keep their stereocentre in MOL, MRV, KET
    and CDXML.
  - MRV (`mrvValence`, `hydrogenCount`) and KET (`implicitHCount`) keep
    non-default hydrogen counts, and MOL V2000 keeps aromatic radicals.
  - Coordination bonds are written to KET (type 9) and CML (`cxn:coord`)
    instead of becoming single bonds.
  - CML reads its own quadruple bonds, and benzyne is written to CTAB, MRV
    and KET with Kekulé bonds instead of reading back as a diradical.
- `parse_inchi` (and `convert` from InChI) inverted sulfoxide, phosphine and
  other lone-pair centres, read only one `/m` mark for several components, and
  turned zwitterions such as betaine into radicals.
- Canonical SMILES had two spellings for some cross-conjugated E/Z systems
  such as dibenzylideneacetone, and could give an unspecified double bond E/Z.
- Canonical SMILES no longer takes seconds or longer on many look-alike
  components or symmetric molecules told apart only by atom map numbers.
- An aromatic nitrogen donating to a metal (`c1ccccn1->[Fe]`) no longer fails
  to kekulize.
- Reading a 3D molfile keeps lower-case (r/s) stereocentres when inverting that
  atom alone gives a different molecule, and ring centres joined by an alkene.
- Molfile and CDXML writers draw ring double-bond E/Z that no previous layout
  could show, by relaxing all atom positions together (up to 96 atoms).
- A lone-pair centre no longer gets its wedge on the stem of a T, which other
  toolkits read as the other configuration.
- Canonical SMILES gives one spelling for an allene whose mark is meaningless
  because one end has two interchangeable ligands (`FC(F)=[C@]=C(Br)C`); the
  mark is no longer written.

## [1.3.13] - 2026-12-24

Error reporting and size limits for malformed or unusually large input, fixes
to stereochemistry, charge and file round trips, faster 3D file reading, and
`embed_smiles_checked`. Note the entries under Changed: some InChIKeys,
pharmacophore fingerprints and written files differ from 1.3.12.

### Added

- `chematic_3d::embed_smiles_checked` (facade: `chematic::threed`): one call from
  SMILES to all-atom 3D coordinates (ETKDG + MMFF94), returned only when the
  optimization converged and bond lengths, atom overlaps and declared
  stereochemistry pass. Inputs with several fragments are refused.

### Changed

- MCP `canonical_smiles`, `moljson_to_smiles`, `representation_router` and
  `molecule_context_pack` accept at most 1,000 atoms, and `explain_smarts` at
  most 500 (all accepted 10,000).
- 3D starting coordinates of long chains are placed without recursion; the
  coordinates are unchanged.
- Reading 3D molfiles ranks only the stereocentres it has to check with the
  accurate CIP engine, and the engine ranks each digraph node once. One PDB
  ligand with a spiro centre (7O09_UXK) reads about nine times faster on the
  development host; outputs on the PDB ligand sets are unchanged.
- **Changes InChI and InChIKeys** of molecules with a dative bond: the donor
  keeps its hydrogens. `N->[Pt](<-N)(Cl)Cl` gave two NH2 groups and now
  reads like the single-bond spelling.
- **Changes pharmacophore features and fingerprints**: N and O are hydrogen
  bond donors only when they carry a hydrogen (acetonitrile, trimethylamine
  and aldehyde O no longer are), and thiol S with an implicit hydrogen now
  is. Stored native pharmacophore fingerprints (2D and 3D) do not compare
  with new ones.
- A molecule V2000 cannot hold (more than 999 atoms or bonds, an atom map
  above 999, a coordinate wider than ten columns) is now written as V3000 by
  the MOL and SDF writers.
- V3000 bond type 10 (hydrogen bond) is read as a zero-order bond, and unknown
  bond types are refused instead of being read as single bonds.
- Checked conversion reports lost R-group numbers and query conditions
  (`M  SUB`, `M  UNS`, `M  RBC`), so `strict` rejects such records.

### Fixed

- Malformed or unusually large input to the SMARTS, InChI and several file
  format readers is now reported as an error. SMARTS and InChI search now
  have limits: 500 nested branches, 1,000 operators in one atom or bond
  expression (the RDKit-compatible SMARTS writer also allows 100 nested
  `$(…)`), a 4,096 `/p` balance, and a work limit for components of more than
  250 atoms. `SmartsError::RecursionDepthExceeded` covers the SMARTS limits.
- The CML, CMLReact and MRV hub readers no longer fail on non-ASCII text
  before the word `molecule`.
- `replace_substructs` kept the text of `/` and `\` while reversing the bond,
  which swapped E and Z (RDKit issue 4781), and dropped the replacement's own
  stereo. `replace_sidechains` dropped E/Z.
- A SMIRKS stereocentre written without H, such as `[C@@:2]` with three
  neighbours, never matched.
- `random_smiles` and `write` could swap the handedness of an allene (RDKit
  issue 9678).
- Bonds perceived with a stated `total_charge` now carry that charge for
  sulfonium, phosphonium, oxonium, iodonium, diazonium and acylium cations,
  and for nitrite, hypochlorite, chlorite, sulfinate, trihalide and
  tetrachloroaluminate anions. Results without a stated charge are unchanged.
- PDB, GRO and PQR output refuses coordinates that overflow their columns, and
  `from_pdb` refuses coordinate fields that are not numbers. PQR keeps long
  residue names.
- A CXSMILES block on a SMILES record is read (coordinates, radicals, stereo
  groups, labels) instead of becoming the title, and written back to SMILES.
- KET and MRV keep R-group numbers.

## [1.3.12] - 2026-12-22

Stereo conversion fixes, faster 3D file reading and structural-alert screening,
and repairs to 3D coordinates from MMFF94 and ETKDG helpers. Note the entries
under Changed and those marked "Changes 3D coordinates": some InChIKeys,
canonical SMILES and generated coordinates differ from 1.3.11.

### Changed

- **Changes InChIKeys and canonical SMILES** of molecules with a ring S+, Se,
  P or As (or nitrogen) stereocentre that has a lone pair and one ring-closure
  bond, such as `C[S@+]1CC[C@H]1C`. Standard InChI, CIP labels, canonical
  SMILES, depiction and 3D now read the tag as RDKit does. Charge-separated
  sulfoxides (`[S+][O-]`) are unchanged.

### Fixed

- **Changes 3D coordinates.** Rust `minimize_mmff94`, `minimize_with_config`
  with `ForceField::MMFF94` and `generate_conformer_ensemble_mmff94` (also
  Python `conformer_ensemble(force_field="mmff94")`) returned stretched bonds:
  their bond term lacked a unit conversion and missing parameters counted as
  zero. They now run the RDKit-compatible MMFF94 field used by Python
  `minimize_mmff94`, and are much faster. Molecules MMFF94 cannot type are
  returned unchanged.
- **Changes 3D coordinates.** Python `Mol.generate_3d_etkdg`,
  `bulk.generate_3d` (default method) and the WASM `generate_3d_etkdg_*`
  functions returned unminimised start coordinates. They now return the
  RDKit-compatible ETKDG conformer (seed 42), or DREIDING-minimised
  coordinates when embedding fails.
- Reading a 3D MOL/SDF file now assigns stereo at spiro and ring-fusion centres
  that have a true R or S label but that RDKit does not list as potential
  stereocentres. Such molecules gain `@`/`@@` in their SMILES.
- Writing MOL, SDF or CDXML no longer drops stereo at centres surrounded by
  other stereocentres: where no wedge reads consistently from both ends, one is
  placed that reads correctly from its narrow end, which is all the formats
  define. Drawings that already expressed every centre are unchanged.
- Reading a 2D MOL, MOL V3000 or CDXML drawing keeps E/Z on a double bond whose
  two substituents differ only by E/Z further along open chains.

### Performance

- PAINS and Brenk alerts (`pains_*`, `brenk_*`, and the `drug_score`, `mcf`,
  `descriptors`, `describe`, `review` and alert-highlighting paths that use
  them) screen all patterns at once and are several times faster. Results are
  unchanged, except that a pattern the screen rules out is now `NotFound`
  even where the search used to run out of budget.
- Rust: new `SmartsSet::outcomes`, one `MatchOutcome` per pattern.
- **Changes 3D coordinates.** `generate_3d()` and Rust `minimize_dreiding`
  (also the DREIDING force-field policy) use analytic gradients and are far
  faster. On 100 ChEMBL molecules the largest per-molecule atom shift had a
  median of 0.004 Å (90th percentile 0.08 Å, maximum 1.8 Å); bond-length,
  clash and stereo check counts were the same as before.
- `recap_decompose` is about 1.7x faster, and `rdkit_autocorr3d` about 2x;
  their output is unchanged.
- Reading a 3D MOL/SDF file is back to 1.3.10 speed (it was 12-15% slower in
  1.3.11 on two PDB ligand sets), and Python `convert_format` from MOL/SDF no
  longer parses the same CTAB twice. Output is unchanged.

## [1.3.11] - 2026-12-22

Standard InChI is now reachable from the `chematic` crate (feature
`native-inchi`), and the non-standard pure-Rust identifiers are renamed
`approximate_*`. For database lookup, use the `standard_*` APIs.

### Added

- `approximate_inchi` / `approximate_inchi_key` (Rust), `approximate_inchi` /
  `approximate_inchikey` (Python `Mol` and `bulk`) and `approximate_*` (WASM):
  clear names for the non-standard pure-Rust identifiers. Values are unchanged.
- Python `bulk.standard_inchi` / `bulk.standard_inchikey`, and the
  `standard_inchi` / `standard_inchikey` formats of `Mol.to_llm_text`.
- WASM `enumerate_stereo_isomers_json` rows also carry `standard_inchi` and
  `standard_inchikey` in `standard-inchi` builds.
- The `chematic` facade crate has a `native-inchi` feature for standard InChI
  and InChIKey. It needs a C compiler and is not part of `full`.
- `SegmentedMappedSnapshot.search_many` accepts per-query thresholds and
  result limits while sharing each segment's verified copy across the batch.
- `SegmentedMappedSnapshot.search_many` amortizes verified temporary copies
  across a bounded batch of fingerprint queries.
- The parallel SDF batch iterator supports context-managed cleanup on early
  exit or exceptions.
- Python snapshot loading accepts `verify_smiles=True` to validate and cache
  the SMILES metadata during loading, including deduplicated snapshots.

### Deprecated

- The old names of the non-standard identifiers: Rust `inchi` / `inchi_key`,
  Python `Mol.inchi` / `Mol.inchikey` / `bulk.inchi` / `bulk.inchikey` and the
  `inchi` / `inchikey` formats of `to_llm_text` (`DeprecationWarning`), and WASM
  `inchi_from_smiles` / `inchikey_from_smiles` / `to_inchi` / `to_inchikey`.
  They keep returning the same values. Rust builds with `-D warnings` that call
  them need the new names.

### Fixed

- Conversions no longer turn a dummy atom (`*`) into carbon. CJSON, CML, MRV
  and KET write and read it; CT, COF, CIF, InChI and other formats with no
  dummy notation return an error, as does standard InChI generation. MRV now
  reads a plain `*` atom, and KET reads `R` labels as dummy atoms. MOL2
  writes and reads the SYBYL dummy type `Du`.
- MRV and KET keep radicals on C, N and O, and CJSON, KET and COF write Kekulé
  bonds where aromatic ones would lose an N-H. CJSON, COF and CT have no
  radical field, and CT has no charge field; `convert_checked` reports these.
- Canonical SMILES of macrocyclic quinoid rings no longer writes a `/` or `\`
  marker that also specifies a neighbouring unspecified double bond, so the
  string is now the same after every rewrite (RDKit issue 8780 family).
- XYZ input: an aromatic N-oxide with a short N-O bond is read as
  `[n+]-[O-]` (Open Babel issues 1360, 2366).
- The molecular formula of `N#N=O` is `N2O`, matching its mass, instead of
  `HN2O-`. RDKit reports `HN2O-` for this drawing.
- `write_mol_with_stereo_report`, `write_mol_v3000_with_stereo_report` and the
  Python/WASM/CLI writers built on them now write double bonds without declared
  E/Z as "either" on caller coordinates, so `CC=CC` no longer reads back as
  `C/C=C/C` (RDKit issues 9356 and 9586). `write_mol_with_coords` and
  `write_mol_v3000` still write the drawing as given.
- Standard InChI output keeps or orients allene and cyclic sulfoxide stereo
  that was previously lost or swapped (#2400, #2401).
- A POSCAR whose lattice vectors span no volume is refused instead of giving a
  CIF with NaN cell values, and atoms in different non-zero SHELX `PART`s are
  no longer bonded to each other.
- CDXML `AbnormalValence` and `Radical` now set the hydrogen count. An
  `ElementList` node, or a `Nickname`/`Fragment` node with no nested fragment,
  is refused instead of read as carbon; tolerant parsing keeps it as `*`.
- CXSMILES radicals (`^n:`) and `c:`, `t:` and `ctu:` now change the molecule,
  as RDKit reads them.
- Wedges on a trivalent arsine, and E/Z of a P=N bond whose phosphorus also
  has a double bond, are read from molfiles.
- Bound phosphine ligand comparison, normalize ordinary hydrogens, and distinguish asymmetric ring arms.
- Read wedge-defined neutral trivalent phosphorus stereo from MOL, V3000
  and CDXML when its substituents are distinguishable.
- Recover some 3D acyclic tetrahedral stereo when remote, retained stereo
  distinguishes the substituents and the geometry and CIP checks agree.
- Recover some constrained bridgehead nitrogen stereochemistry from 3D MOL
  coordinates using conservative ring and geometry checks. Uncertain or
  explicitly unspecified cases remain unassigned.
- Published-wheel verification distinguishes connection failures from a
  missing PyPI distribution even when `PIP_RETRIES=0`.
- Crates.io retry reconciliation stops when any registry observation is
  unavailable, instead of treating a later 404 as conclusive absence.

### Changed

- MCP `representation_router` and `molecule_context_pack` return standard
  InChI (`InChI=1S/...`) instead of the non-standard `InChI=1/...`. Building
  `chematic-mcp` now needs a C compiler unless default features are disabled.
  `identifiers.inchi` is `null`, with `inchi_error`, when InChI is refused.
- The RDKit migration guides, Japanese cookbook, quickstart notebook and READMEs
  direct InChI and InChIKey users to the standard APIs.
- Reuse an exact fingerprint hit for low-threshold Top-1 searches instead of
  scanning the index again; tied hits retain original input order.
- Skip unnecessary 3D stereo refinement for centres with identical simple
  terminal ligands, while keeping isotope-distinct ligands eligible.
- Python prepared fingerprint indexes save in the portable CHPYIDX2 format by
  default. Use `portable=False` for the version-bound legacy envelope; readers
  before 1.3.10 cannot open CHPYIDX2. Portable SMILES integrity is checked on
  first access rather than during index load.

## [1.3.10] - 2026-12-19

### Added

- Python and WASM expose evaluated isotope masses and approximate isotope distributions, including labeled isotope envelopes.
- Trajectory tools support additional DCD and TRR frame fields and GRO writing and conversion.
- Conformer deduplication supports bounded symmetry search and independently validated witnesses.
- WASM exposes point-charge potential grids.
- Search ordered, manifest-verified fingerprint snapshot segments, with selection of individual segments and Python mapped-file support.
- Filter elements by physical-property ranges and inspect electron counts through the supported bindings, CLI and MCP.
- Trajectory readers support atom selection and mapping PDB selections to trajectory frames.
- Checked MOL/SDF conversion can report unresolved input stereo before round-trip comparison.
- The Playground adds isotope spectra, point-charge potential slices, conformer comparisons and trajectory playback.

### Fixed

- RDKit-compatible topological torsion fingerprints retain RDKit behavior for triangular rings.
- XYZ to SDF conversion preserves zwitterion charges.
- Preserve reaction roles in CDXML, wide atom maps in RXN, and unresolved 2D wedges in CDXML conversion.
- Preserve bridgehead and spiro stereochemistry in SMILES output and trivalent phosphine stereo from 3D coordinates.
- Correct selected MMFF94 parameters and bond-order handling, and count hydrogens consistently in EState descriptors.
- The segmented-search benchmark runs on Windows, where peak RSS is unavailable from Python's resource module.
- Trajectory conversion reports source metadata that cannot be represented in the output format.
- WASM tests load their built packages explicitly, and conformer batch checks require generated conformers.
