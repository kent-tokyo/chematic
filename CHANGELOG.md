# Changelog

This file summarizes user-visible changes. Exact validation and performance claims belong to dated records tied to the artifact, corpus, comparator, options and host.

Older notes are preserved in the [v1.2.10–v1.2.13 archive](docs/archive/changelog-v1.2.10-through-v1.2.13.md), [v1.2.0–v1.2.9 archive](docs/archive/changelog-v1.2.0-through-v1.2.9.md), [v1.0.42–v1.1.9 archive](docs/archive/changelog-v1.0.42-through-v1.1.9.md) and [earlier archive](docs/archive/changelog-through-v1.0.41.md). Tagged releases and [GitHub Releases](https://github.com/kent-tokyo/chematic/releases) retain publication history.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and public releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed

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

### Documentation

- `are_identical` and `mol_hash` compare `Mol.smiles`, which keeps the aromatic
  or Kekulé form that was read. The `are_identical` example that said otherwise
  is corrected, and the quickstart now says which keys deduplicate compounds.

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

- The pure-Rust `parse_inchi` reads more InChIs back into a structure that
  writes the same InChI: E/Z next to a hydrogen or a radical (the hydrogen is
  written out, as in `[H]/N=C/C`), `/q` with `/p` zwitterions such as
  `[NH3+]CC[O-]`, and noble-gas, triiodide and high-charge metal compounds.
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
- `chematic-names-en`, an offline table of English compound names, trivial
  names included, from Wikidata (CC0), behind the `en-names` feature of
  `chematic-resolver` (`Dictionary::english()`). The name parser does not use
  it (#2463).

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

## [1.3.9] - 2026-12-18

### Fixed

- MOL, V3000 and CDXML reading: an exocyclic double bond whose two ring
  neighbours differ only through another stereo element in the same ring
  (1,3-diethylidenecyclobutane, a 3-substituted alkylidenecyclobutane, spiro
  and cyclohexylidene analogues; CIP Validation Suite VS188, VS190, VS214,
  VS248, VS299) keeps its drawn E/Z, as the SMILES reader already did. 1.3.8
  dropped it and wrote such bonds "either" from CDXML to MOL.
- SMILES: three-coordinate nitrogen stereo on an atom with a conjugated
  bond (e.g. the aryl-bonded bridgehead nitrogens of Tröger's base) is read
  and written with its OpenSMILES meaning. The RDKit lone-pair spelling for a
  nitrogen with one ring-closure bond now applies only where RDKit keeps the
  centre (sp3, no conjugated bond). 1.3.8 read the CIP Validation Suite's
  VS132 as the impossible (R,S) and wrote both nitrogens inverted from MOL,
  V3000 and CDXML input.
- Release: the Release workflow now builds, publishes and verifies the
  `chematic-names-cjk` package, so `pip install "chematic[names]"` works for
  new releases (1.3.8 published `chematic` without it). A manual run with
  `names_cjk_tag` publishes it for an existing tag. CI installs the built
  dictionary wheel and resolves Japanese, Chinese and Korean names offline.

### Changed

- RDKit-compatible Morgan fingerprints compute each atom's implicit
  hydrogen count once instead of twice (about 7% fewer instructions for
  Morgan on the RDKit.js 10k corpus). Fingerprints are unchanged.

- Python: `PreparedFingerprintIndex.from_smiles` takes `threads=` (1 to 64,
  default 1) to compute fingerprints in parallel, runs without the GIL and
  reads the input in blocks instead of copying the whole SMILES list. The
  stored SMILES share one buffer, and `save_snapshot` no longer copies them.
  Indexes, search results and snapshot bytes are unchanged.
- Rust: `PreparedFingerprintIndex::reserve`, `PreparedFingerprint` and
  `PreparedFingerprintIndex::push_prepared` let callers prepare fingerprints
  on several threads and append them in input order.
- Rust: a `Molecule` value is 288 bytes instead of 568 on macOS arm64 with Rust 1.100.0. Its rarely used
  metadata tables (stereo neighbour order, bond directions, R-group labels,
  atropisomers, ring-closure keys, …) are allocated on first use. About 6%
  less memory per parsed molecule on the RDKit.js 10k corpus; parsing speed
  and every output are unchanged.

### Added

- Python bulk APIs that run on several cores with the GIL released and give
  exactly the per-row results: `chematic.bulk.canonical_smiles`
  (`Mol.smiles`), `bulk.rdkit_smiles` (`Mol.rdkit_smiles`; `None` where it
  raises), `bulk.inchi` and `bulk.inchikey` take a list of SMILES and
  `n_threads`; `bulk.read_sdf(path, ...)` returns
  `list(iter_sdf_checked(path, ...))`, framing records in file order and
  parsing them in parallel. On a 4-core Linux host: canonical SMILES, RDKit
  SMILES and InChI about 3.6x faster than per-row calls on 22.7k SMILES;
  SDF reading about 2.3x on 10k records. Rust: `SdfFileReader::next_raw` and
  `SdfRawRecord::parse` split framing from parsing with identical results.
- `chematic.bulk.descriptors` and `bulk.descriptors_array` release the GIL
  while computing (results unchanged).
- 3D preset for poses close to crystal structures: Python
  `mol.pose_accuracy_conformers()`, JavaScript `pose_accuracy_conformers_json(seed)`
  and Rust `pose_accuracy_conformer_ensemble`. It is exactly the compact
  ensemble with 10 conformers and MMFF94's distance-dependent dielectric
  (`compact_conformer_ensemble(10, dielectric="distance")`), now available from
  JavaScript too. Opt-in; the 3D defaults stay RDKit-compatible.

## [1.3.8] - 2026-12-16

### Added

- New crate `chematic-resolver`: resolve compound names in any language
  (English, Japanese, Chinese, Korean), CAS numbers, SMILES, InChI,
  InChIKey and PubChem CIDs through PubChem PUG REST. Network access is
  opt-in: the default build has no network code (`http` feature or a
  caller-supplied transport). Several matches are reported as `ambiguous` /
  `ambiguous_stereo` instead of taking the first hit. Synonyms can be
  filtered by language (by script; Han-only names count as both ja and zh).
- Python: `chematic.resolve(query, provider="pubchem")` returns one
  `Compound` (`cid`, `iupac_name`, `smiles`, `inchikey`, `synonyms(lang=)`,
  `molecule()`); it raises `AmbiguousNameError` when several compounds match.
  `resolve_all` returns every match. `provider` is required, so nothing is
  sent unless asked. HTTP uses the standard library.
- MCP: new `resolve_compound` tool (24 tools in total).
- New optional data package `chematic-names-cjk` (crate and Python package,
  CC0 data from Wikidata): 44,626 Japanese/Chinese/Korean compound names
  for 20,802 compounds with InChIKey/SMILES/CAS/CID, 1.3 MB compressed.
  PubChem's name search has almost no CJK names, so these names are looked
  up locally and only the InChIKey is sent to PubChem. It is not part of
  any default install. In 1.3.8 it is published on crates.io only (cargo
  feature `cjk-names` on `chematic-resolver` / `chematic-mcp`); the Python
  package behind `pip install "chematic[names]"` and
  `chematic.resolve(name, provider="local")` follows in a later release.
- `MmcifStructure.sasa(selection)` (Rust `MmcifMacromolecule::sasa`):
  Shrake-Rupley solvent-accessible surface area of an mmCIF selection, per
  atom and per residue, split into polar, apolar and unclassified, with
  ProtOr radii (FreeSASA's default classifier) for standard amino-acid and
  nucleotide atoms. Per-atom areas equal FreeSASA 2.2.1's Shrake-Rupley
  result on the same atoms. Selections spanning models or alternate
  locations, and elements without a radius, are refused.
- Lean 4 (`formal/`): theorem catalog, frozen statements and an axiom and
  statement-hash audit for all formal projects. New proofs, each checked
  against the Rust code:
    - Tanimoto search pruning and ranking (`formal/fp`).
    - Ring sets as cycle bases.
    - The aromatize → kekulize round trip.
    - Canonical SMILES isomorphism certificates.
    - The SMARTS atom-label screen.
    - MCS branching.
    - 3D geometry (`formal/geom`): RMSD pose invariance, DG bound smoothing,
      MMFF94 pair-term gradients, and R/S and E/Z under rotations and
      mirror images.

  The new [formal verification page](docs/reference/formal-verification.md)
  lists every theorem and what each check covers. The Rust code itself is
  tested against these proofs, not proved.
- Rust can search several fingerprint snapshot queries with different
  thresholds and result limits in one verified pass, with per-query work
  counts.
- Rust can open a verified private copy of a fingerprint snapshot and search
  it repeatedly while reading only fingerprints that can meet the threshold.
  It chooses between a sequential read and a candidate-only read from the
  candidate count (for batches, the union over all queries); results are the
  same either way.
- Rust `chematic_smarts::find_mcs_rdkit_default_checked` and
  `find_mcs_rdkit_checked` run MCS with RDKit `FindMCS`'s defaults
  (`CompareOrder` bonds, bond-first objective) and report early stops. The
  existing `find_mcs*` functions keep their defaults (`CompareOrderExact`,
  atom-first), so Rust callers see no change.
- Rust and Python can run several prepared fingerprint index queries in one
  bounded batch, each with its own threshold and top-k limit. Results match
  individual searches, including IDs and tie order; Python can use a private
  thread pool and releases the GIL.
- Rust can run exact Tanimoto searches across an ordered sequence of verified
  fingerprint snapshot segments, merging hits into global top-k results with
  limits on segments, entries, queries and result slots.
- Exact fingerprint searches screen candidates with parity folds before the
  full fingerprint comparison, which is still always made.
- Explorer starts with the Lite WASM bundle and loads the full module only for
  PAINS, similarity, structure previews, details or SDF input.

### Changed

- MCP `name_to_smiles` now goes through `chematic-resolver`: it accepts
  full-width characters, reads PubChem's current `SMILES` property (and the
  older `IsomericSMILES`), adds `cid` to its result, and fails with
  `PUBCHEM_AMBIGUOUS` (candidates in the error details) instead of returning
  the first hit when a name matches several compounds.
- The WASM MCS functions (`mcs_smiles_json`, `mcs_smiles_json_with_ring_config`)
  and the MCP `find_mcs` / `find_mcs_checked` tools now use RDKit `FindMCS`'s
  defaults, like Python. WASM option defaults are `bondCompare: "order"` and
  `bondCountFirst: true`; pass `{bondCompare: "order_or_aromatic",
  bondCountFirst: false, maxSearchNodes: 1000000}` for the 1.3.x results.

- The Python MCS functions (`find_mcs`, `find_mcs_checked`,
  `find_mcs_smarts_checked`) now default to RDKit `FindMCS`'s defaults:
  `bond_compare="order"` (RDKit `CompareOrder`: single and aromatic bonds
  may match) and bond-first optimisation (`bond_count_first=True`, new on
  `find_mcs` and `find_mcs_checked`). Through 1.3.x the defaults were
  `"order_or_aromatic"` (`CompareOrderExact`) and atom-first; pass
  `bond_compare="order_or_aromatic", bond_count_first=False,
  max_search_nodes=1_000_000` to keep the 1.3.x results. The Rust
  `find_mcs*` defaults are unchanged; use `find_mcs_rdkit_default_checked`
  for the RDKit defaults in Rust.
- The default MCS search-node limit (used when no `timeout_ms` is given) is
  20,000,000 instead of 1,000,000 (`chematic_smarts::DEFAULT_MAX_SEARCH_NODES`),
  so pairs RDKit finishes in seconds, such as the three ChEMBL 36 pairs in
  `scripts/benchmarks/fixtures/mcs_chembl36_early_stops.json`, no longer stop
  at the limit.
- `Mol.find_matches_rdkit_parity` and `SmartsQuery.match_indices_rdkit_parity_batch`
  default to `profile="2026.09.1"` (RDKit 2026.09 ring list for `[R<n>]`);
  pass `profile="2026.03.6"` for the previous default.

### Fixed

- `chematic-depict`: 2D layouts are now bit-identical on every platform.
  The layout called `f64::sin`, `cos`, `sin_cos`, `atan2` and `hypot`,
  which use the platform C library; their last bits differ between glibc,
  Apple and MSVC, and tied candidate directions were ranked by those bits,
  so paclitaxel drew a crossing bond on Linux and none on Windows. These
  calls now go through the pure-Rust `libm` crate, as `chematic-3d` does.
  Coordinates can change in the last bits, and occasionally a branch takes
  the other of two equally good directions.
- Python `convert_format` between drawing formats (MOL/SDF/V3000 to MOL,
  SDF, V3000 or CDXML) now writes the source file's own 2D drawing instead
  of a fresh layout, as RDKit does. A double bond whose E/Z only stereo in
  its otherwise equal branches defines (graph perception cannot see it) is
  kept as drawn on file coordinates rather than written "either"; chematic's
  own layouts still write it "either". CIP Validation Suite hard cases:
  stereo losses 293 -> 245, flips unchanged.

- On macOS arm64, RDKit-compatible distance bounds, seeded ETKDG coordinates
  and MMFF94 energies and optimization now round multiply-adds as RDKit's
  clang-built macOS arm64 wheel does, and match RDKit 2026.09.3 there bit for
  bit on the 492-molecule platform sample (ETKDG was 206/492). Linux x86-64
  and Windows results are unchanged; Linux arm64 is recorded, not matched. See
  [the record](benchmarks/2026-12-16-macos-arm64-3d-parity/README.md).
- Python `Mol.rdkit_mol_block_2d()` warns with `StereoLossWarning` when the
  molecule has square-planar, trigonal-bipyramidal or octahedral centres,
  which a MOL block cannot hold (the block is unchanged; `strict=True`
  raises). The stereo-loss message calls them "non-tetrahedral centres"
  instead of "square-planar centres".
- 2D layout: a narrow fork that no turn of its branches can open (an
  isopropoxy group boxed in by a neighbouring ring) is tried again with the
  group mirrored across its two-connected parent's bond, kept only with no
  more clashes or crossings. On the rdkit-js 10k development set rows with a
  narrow fork drop from 8 to 5 (narrow atoms 10 to 5); clash and crossing
  counts are unchanged.
- MOL V2000/V3000 readers: atoms without a valence field take RDKit's
  default valence for Ge, Te, Sb, Bi, Pb, Po, Al, Ga, In, Mg and Ca too, so
  `[GeH3]` no longer loses its hydrogens when read from a molfile (CIP
  Validation Suite VS015).
- Drawings written with chematic's own layout (MOL V2000/V3000, CDXML,
  `convert_format`): a double bond made stereogenic only by a stereocentre
  or another double bond across a ring (`C/C=C1\CC[C@H](C)CC1`), or by
  two open-chain branches that differ only in E/Z (`CC=C(C/C=C\C)C/C=C/C`), is now
  drawn as its `/` `\` markers declare, and written "either" (wavy in
  CDXML) when it has none. Before, the fresh layout drew it in an arbitrary
  geometry that readers took as E or Z. On the CIP Validation Suite hard
  cases (276 structures, 6,378 conversions), silent E/Z or R/S inversions
  52 → 6. CDXML "either" marks (wavy single bonds) now begin at the
  double-bond atom, so readers that read the wavy bond's begin atom find it.
  A declared E/Z that the layout can only draw with both substituents of an
  end on one side (fused medium rings) is written "either" instead of as a
  drawing that readers may take as the other isomer.
- SMARTS `d` (non-hydrogen degree) counts hydrogen neighbours with an isotope
  label above 1, as RDKit does: `[2H]C([2H])Cl` has a `d3` carbon.
- Ring augmentation for aromaticity perception adds at most 128 rings to the
  SSSR, so it returns on dense ring systems (a complete bipartite graph, or a
  misread bond table read as MOL) instead of growing through every cycle of
  one size. Molecules are unaffected: over the repository's SMILES corpora it
  adds at most 17.
- 3D shape descriptors use average atomic weights for every element and
  isotope masses for labelled atoms; RDKit-compatible checked descriptors
  reject wildcard atoms instead of treating them as carbon.
- 3D stereo assignment compares a labelled isotope with an unlabelled atom's
  most abundant isotope, and adds duplicate atoms for double and triple bonds
  in branch priorities, so these cases are no longer inverted.
- 3D coordinate comparison uses constant extra memory and rejects
  unrepresentable differences. Conformer RMSD, USR and duplicate searches
  reject or skip conformers whose atom count changed, instead of panicking.
  Checked bond, angle, dihedral and canonicalization operations reject
  intermediate overflow.
- Stereo depiction widens narrow forks again after stereo layout, keeping
  every wedge and E/Z bond that was already expressible.
- CIF and mmCIF values with an internal quote are read whole, mmCIF output
  quotes values containing `#`, and symmetry translations are reduced
  without overflow.
- FPS reading and writing reject repeated headers, a zero bit width and record
  identifiers with extra separators.
- Moran and Geary autocorrelation give identical results for renumbered
  molecules. MACCS skips ring-size searches that cannot succeed.

### Validation

- Pre-registered holdouts: SMARTS/MCS default calls against RDKit 2026.9.3,
  and 3D holdout v7 (PDB 2016H1), where Linux and Windows match RDKit on
  every molecule. The conformer-ensemble guide recommends
  `compact_conformer_ensemble(10, dielectric="distance")` when poses should be
  close to crystal structures.
- Exact-match latency is measured on ten million PubChem rows. Release
  verification retries a PyPI artifact the index does not yet serve.

## [1.3.7] - 2026-12-14

### Added

- Rust can compare two coordinate sets under a fixed atom mapping, with
  optional atom weights and per-atom displacement statistics. It can also
  screen conformer ensembles for geometry and stereo with explicit work
  limits, and report checked torsion distributions and search completeness.
- Checked XYZ and PDB writers report or refuse unrepresentable coordinates
  and fields. The MOL2 audit reports input problems, and the SDF conformer
  interchange preserves record identity and provenance.
- Rust can inspect fingerprint index snapshots before reuse and scan them
  with bounded memory. The Lite WASM package exposes bounded SMARTS matching
  and more descriptors for browser search.

### Fixed

- Prepared fingerprint indexes again use population buckets to accelerate
  Tanimoto searches. Threshold boundary decisions and hit order are preserved.
- Explorer streams SMILES files in bounded batches with source line numbers.
  CSV imports, exports, worker replies and similarity results are checked
  more closely, including invalid and incomplete input.
- Checked conversion reports more metadata fields. XYZ, PDB and MOL2 readers
  reject malformed numeric fields or unsafe input sizes. CIF extraction
  handles skewed cells more carefully, and periodic geometry reports
  ambiguous bond images.
- MCS stops when its search budget is exhausted and reports incomplete work
  as such. SVG preflight uses the rendered label geometry, and 2D layout
  improves spacing at narrow forks.

### Validation

- Exact-match, near-threshold similarity, MCS, CIF, MOL2 and 3D benchmarks
  validate input identity, result accounting and failure states. Published
  1.3.6 measurements remain attributed to the measured artifacts.

## [1.3.6] - 2026-12-13

### Highlights

This release adds RDKit-compatible MHFP and SECFP fingerprints, bulk
2D descriptors in Python, and constrained 3D workflows in WASM. It also
improves molecule comparison, checked conversion, crystal input validation,
and Explorer import diagnostics.

### Added

- Checked conversion can require title, property or coordinate preservation.
  CLI, Python and WASM accept policy suffixes such as `strict+properties`.
  Rust callers can use `HubCheckOptions` with
  `hub_convert_checked_with_options`.

- `chematic-crystal` exposes signed lattice volume and an exact basis
  permutation to a right-handed `PeriodicStructure`. `chematic-crystal` and
  `chematic-core` expose their Cargo package versions via `VERSION`.

- RDKit-identical MHFP and SECFP: `chematic_fp::rdkit_mhfp` / `rdkit_secfp`
  and Python `Mol.rdkit_mhfp`, `Mol.rdkit_secfp`, `Mol.rdkit_secfp_numpy`,
  `Mol.rdkit_mhfp_shingles` (`rdMHFPFingerprint.MHFPEncoder` `EncodeMol`,
  `EncodeSECFPMol`, `CreateShinglingFromMol`, RDKit 2026.09; all options).
  The shingle SMILES come from a port of `pathToSubmol` + `MolToSmiles` on
  the RDKit model (`chematic_smiles::rdkit::rdkit_mhfp_shingling`), with
  ring shingles from the relevant cycles. Identical to RDKit 2026.09.3 on
  rdkit-js 10k, stress-v1 and the ChEMBL 5k corpus, also for all-H-explicit
  spellings (`scripts/validation/rdkit_mhfp_secfp_parity.py`).
  `normalize_hydrogens=True` (opt-in) rewrites the molecule as RDKit's
  canonical SMILES first, so explicit-hydrogen spellings (`[CH3]`, molfile H
  counts) give one fingerprint (RDKit discussion 9989).
- `chematic.bulk.rdkit_descriptors(molecules, names=None)`: RDKit's 217 2D
  descriptors for SMILES strings and/or `Mol` objects in parallel with the
  GIL released, returning `(names, values, valid)`. Rows stay aligned with
  the input: an unparsable SMILES or `None` gives a NaN row (RDKit
  discussion 9703). About 3x faster than a Python loop over
  `Mol.rdkit_descriptors` on 4 cores.
- MCP tool `compare_smarts`: for an old and a new SMARTS and up to 100
  `{id, smiles}` rows, the ids the rewrite gains and loses (each with the
  smallest example), the both/neither counts, and undetermined rows with the
  reason (invalid molecule, old or new match limit). Each row is matched as
  `smarts_match` matches it; invalid queries and duplicate ids refuse the
  request.
- WASM `MolHandle.rdkit_mmff_energy(coords_json, variant)` and
  `rdkit_mmff_optimize_json(coords_json, max_iters, variant)`: RDKit-compatible
  MMFF94/MMFF94s energy and `MMFFOptimizeMolecule` at caller coordinates, the
  same kernels as Python `Mol.rdkit_mmff_energy` / `rdkit_mmff_optimize`.
- RDKit `EmbedParameters` `SetBoundsMat`, `boundsMatForceScaling` and
  `SetCPCI` for RDKit-compatible embedding: `RdkitEmbedExtraOptions`
  `bounds_matrix` / `bounds_mat_force_scaling` / `cpci` and Python
  `Mol.rdkit_embed` / `rdkit_embed_multiple_confs` keywords `bounds_matrix`,
  `bounds_mat_force_scaling` and `cpci={(i, j): charge_product}`. As in RDKit a
  user bounds matrix is used without smoothing, must match the atom count and
  is ignored for multi-fragment molecules. Against RDKit 2026.09.3 (seed 42,
  300 single-fragment molecules from the RDKit.js 10k corpus, 100 per option)
  coordinates agree within 0.01 Å for 100/100 in each lane.
- WASM `MolHandle` bindings for RDKit-compatible coordinate-map embedding,
  conformer RMS pruning and restrained force fields:
  `rdkit_embed_with_coord_map_json`, `rdkit_constrained_embed_json`,
  `rdkit_embed_multiple_confs_json` (optional `pruneRmsThresh` and coordinate
  map), `rdkit_prune_conformers_by_rms_json` and
  `rdkit_force_field_optimize_json` (MMFF94/MMFF94s/UFF with fixed points and
  distance, angle, torsion and position restraints, the JSON form of Python's
  `MolecularForceField`). Against RDKit 2026.09.3 on 60 molecules: restrained
  MMFF94 and UFF energies before and after minimization agree for 60/60
  (relative 1e-4, same status) and RMS pruning keeps the same conformers for
  60/60.

### Changed

- High-threshold similarity searches can screen impossible Tanimoto matches
  with exact bounds. Boundary hits and result ordering are preserved.
- Explorer retains SDF properties and stereo warnings and includes source
  line numbers and parse diagnostics in import results.

### Fixed

- Checked conversion rejects aliased input and output paths and refuses to
  resume when the supplied input ends before the recorded checkpoint.
- Parsers reject unsafe count fields and nonfinite inputs in CIF and POSCAR.
  Crystal and trajectory calculations add bounds and finite-result checks.
- Random SMILES preserves unspecified bond stereo, and atom renumbering
  preserves vacant slots in non-tetrahedral stereo.

- Python `find_mcs` and `find_mcs_checked` preserve matched formal charges
  and isotope labels in the returned molecule, including isotope wildcards
  with additional atom constraints. With `match_chiral_tag`, they also
  preserve absolute tetrahedral stereo whose four ligands still define
  a stereocenter in the result.

- `mhfp` / `mhfp_config` (chematic's own MinHash fingerprint) gave different
  values for the same molecule written with redundant hydrogen brackets
  (`CC(=O)O` vs `[CH3]C(=O)[OH]`, Tanimoto 0.74): a hydrogen count that
  valence inference would give is now ignored when building fragment
  shingles. Values for inputs without such brackets are unchanged.
- Molecule diff now reports reversed dative bond directions as changes and
  verifies aromatic/Kekulé equivalence per bond instead of masking changed
  bond orders or treating dative, triple or zero-order bonds as aromatic.
- IUPAC names: a ketone or aldehyde carbon on an acid/amide chain is now part
  of the parent chain and cited as `oxo` (`4-oxo-4-phenylbutanoic acid`, not
  `3-benzoylpropanoic acid`; `3-oxobutanoic acid`, not `acetylacetic acid`).
  Prefixes that alphabetize alike (`butyl`, `tert-butyl`) and symmetric
  chains now get one fixed numbering (`1-butyl-4-tert-butylbenzene`,
  `2-bromo-4-chloropentane`) whatever the atom order.
- V2000 MOL/SDF output preserves representable non-node hydrogen counts on
  unlabeled wildcard atoms using the atom valence field.
- `iupac_name_stereo`: meso compounds no longer change name with atom order
  (`(2R,3S)-butane-2,3-diol` every time, never `(2S,3R)`), and
  pseudoasymmetric centres get lowercase `r`/`s`
  (`(2R,3r,4S)-pentane-1,2,3,4,5-pentaol`), matching RDKit's `rdCIPLabeler`.
- Molecule diff and checked conversion now detect changed non-node hydrogen
  counts on wildcard atoms instead of reporting them as preserved.
- CIF symmetry operations written with decimal translations (`-x,y+0.5,-z+0.5`)
  are read: a decimal within 1e-3 of a fraction with denominator 1, 2, 3, 4,
  6, 8 or 12 counts as that fraction. Other decimals are still refused.
- Python `Mol.atom_table` and its RDKit-compatible atom wrapper now report
  wildcard atoms as `*` with atomic number 0, including their stored H count.
- `cif_molecules` (found on the consumed COD v2 set): a Be, group 13, 14
  or 15 centre bonded past its highest valence is an "ate" anion (PF6-,
  AlR4-, SiO5-, SnS6 2-, BeCl4 2-) instead of an RDKit-invalid neutral
  atom; a THF, water or alcohol O coordinated to a metal keeps the metal
  bond instead of losing it to the O bond limit; a Cl/Br/I bonded to a
  non-halogen has no halogen–halogen bond (disordered solvent images);
  molecules with more than 32 independent rings get no stereo marks, which
  ends two runs past 120 s / 4 GB.
- The chematic atom-record MolJSON reader and writer now retain wildcard atoms
  as `"element": "*"` instead of writing the internal carbon placeholder.
- RDKit-compatible MMFF94 typing now follows RDKit 2026.09 for halogens:
  2-coordinate or charged iodine, iodide and other non-terminal halogens are
  left untyped (MMFF94 setup fails, as `MMFFHasAllMoleculeParams` is False
  in RDKit), isolated neutral halogens take the halide type, and the
  perchlorate chlorine type needs four oxygen neighbours. Found by the new
  cross-platform 3D lane (RDKit.js 10k sample row `[I]1C2=C(C=CC=C2)C3=C1C=CC=C3`).
- RDKit-compatible RMS pruning (`rdkit_prune_conformers_by_rms`,
  `prune_rms_thresh`) now treats rings written in Kekulé form as aromatic, as
  RDKit's sanitized self-match does, so ring flips count as symmetric. On 300
  molecules from the RDKit.js 10k corpus (10 conformers, thresholds 0.5 and
  1.0 Å) the kept conformers match RDKit 2026.09.3 for 599/600 cases (514
  before); the remaining case is a perchlorate salt.

### Validation

- Compare standard InChI and InChIKey across the published Python wheel,
  npm package and crates.io CLI for the fixed release corpus.
- The million-molecule SMARTS, Morgan and TPSA comparison now includes
  measurements from the published **1.3.5** macOS arm64 wheel. See the
  [measurement record](benchmarks/2026-12-13-wheel-135/README.md).

- `cross-platform-rdkit-parity.yml` gains a 3D lane: on Linux, macOS arm64
  and Windows runners, seeded ETKDGv3 coordinates (seed 42, within 0.01 Å),
  MMFF94 energy at RDKit's coordinates and `MMFFOptimizeMolecule` from them
  are compared with the same-platform RDKit 2026.09.3 wheel on a 500-row
  RDKit.js 10k sample, and the WASM package is compared with Linux RDKit on
  the same inputs (`scripts/validation/rdkit_3d_platform_parity.py`,
  `rdkit_3d_wasm_parity.cjs`). First results: Windows matches RDKit exactly
  (ETKDG 492/492, MMFF energy 492/492, MMFF optimize 479/479, maximum
  difference 0). On macOS arm64, MMFF energies agree for 492/492 (within
  1e-11), but seeded coordinates agree for only 206/492 and optimized
  coordinates for 469/479: RDKit's clang build fuses multiply-adds where the
  compiler chooses. There, only energies are gated. A smoothed-bounds lane
  shows where the paths first diverge: bounds are bit-identical on Linux and
  Windows (492/492) but on macOS arm64 only 8/492 (differences up to
  1.4e-14 Å). The WASM build matches MMFF energies 492/492 (within 2e-13).

## [1.3.5] - 2026-12-11

### Compatibility

Three default behaviours change (details under Changed), and one npm package
is new.

- The pure-Rust InChI fallback now marks its output non-standard
  (`InChI=1/`, InChIKey characters 24-25 `NA`). Standard InChI from the IUPAC
  library (`native-inchi`, now also in WASM) is unchanged; see
  [InChI migration](docs/reference/inchi-migration.md).
- x86-64 wheels and binaries target x86-64-v2 (hardware POPCNT); CPUs older
  than x86-64-v2 can no longer run them.
- WASM SMARTS matching checks query isotopes by default, as RDKit does; pass
  `{"useIsotopes": false}` for the previous behaviour.
- `@kent-tokyo/chematic-lite`: a small browser WASM build with the same
  results as `@kent-tokyo/chematic` for SMILES, SMARTS, fingerprints,
  common descriptors and 2D SVG.

### Performance

- `SmartsSet` target screening is cheaper: bond classes are evaluated once
  per distinct bond order instead of per bond, label-pair edge counts use a
  dense table instead of hashed keys when the set has at most about 100
  distinct atom labels, two-bond path filtering uses a bit set, and atom
  degree and hydrogen count come from one neighbour pass. With the release
  build profile, 2,000 ChEMBL molecules (parse + match against 100 PAINS
  patterns) take 7% fewer instructions. Matches are unchanged against main on
  36k molecules for both the 100-pattern set and the 480-pattern PAINS
  catalog plus 20 extra patterns.
- RDKit-model gate and ring work trimmed: the parse-time check of whether a
  molecule needs RDKit's own sanitization judges two-ring aromatic systems
  (indole, quinoline, purine, ...) ring by ring from their three paths
  instead of a breadth-first search per aromatic bond; relevant-cycle path
  enumeration reuses one path buffer; and the RDKit-model aromaticity pass
  checks each fused ring subset with reusable scratch instead of fresh
  per-subset tables. With the release build profile, on 2,000 ChEMBL
  molecules (parse + op) parsing takes 5%, TPSA 6%, RDKit Morgan 4% and
  100-PAINS `SmartsSet` matching 3% fewer instructions; which molecules take
  the RDKit-model path, aromatic views, TPSA, fingerprints and SMARTS
  matches are unchanged on 36k molecules.
- SMILES parsing no longer allocates a string per atom symbol or hashes
  ring-closure labels (labels below 100 use a direct table): parsing 2,000
  ChEMBL molecules takes 14% fewer instructions. RDKit-parity aromaticity
  checks which ring subsets of a fused system are connected with a table
  built once per system instead of regrouping each subset's bonds: RDKit
  Morgan and 100-PAINS `SmartsSet` matching take 8% and 7% fewer
  instructions. Parsed molecules, aromatic views, TPSA, fingerprints and
  SMARTS matches are unchanged.
- RDKit-parity aromaticity reads the ring of every ring system that is a
  single simple cycle straight off the graph and runs the relevant-cycle
  search only over the remaining fused systems. On 2,000 ChEMBL molecules
  (parse + descriptor) TPSA takes 6% and RDKit Morgan 5% fewer
  instructions, and Kekulé-written inputs 17% fewer for perception; every
  aromatic view, TPSA, fingerprint and SMARTS result is unchanged.
- `SmartsSet` counts only the bond and two-bond-path features that some
  pattern in the set needs, in a dense per-set slot array instead of a
  per-molecule hash map, and classifies each target bond once. Matching 100
  PAINS patterns over 2,000 ChEMBL molecules (parse + perception + match)
  takes 18% fewer instructions; the matching indices are unchanged.
- SMILES parsing reserves the atom and bond arrays from the input length
  (letters bound the atoms, ring-closure digits the extra bonds), removing
  repeated growth: 11% fewer instructions for parse alone on the same
  2,000 molecules, same molecules out.
- x86-64 wheels and binaries built from this repository target x86-64-v2
  (SSE4.2 and POPCNT; every x86-64 CPU since 2009). Bit counts now use the
  hardware instruction: Tanimoto threshold search over 50,000 fingerprints
  is about 3.6x faster. CPUs older than x86-64-v2 can no longer run the
  published x86-64 wheels; building from the sdist still works there.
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
- Canonical SMILES: symmetric branches carrying literal `/`/`\` E/Z markers
  are now recognised as equivalent during the tie-breaking search (the
  mapping must carry every marker onto a marker read from the same end), so
  each such pair no longer doubles the search. A ChEMBL phosphorus dendrimer
  with 18 symmetric stereo alkene/imine units took about 9 minutes, now
  4 ms. Output identical to the previous release on 58,916 corpus molecules
  and 39,115 symmetric E/Z variants and random respellings.

### Added

- Python `chematic.bulk.rdkit_tpsa(smiles, n_threads=None)` and
  `chematic.bulk.rdkit_morgan(smiles, radius=2, nbits=2048,
  include_chirality=False, n_threads=None)` parse and compute straight from
  SMILES with the GIL released, without a `Mol` per row; values equal
  `Mol.rdkit_tpsa` and `Mol.rdkit_ecfp_config`, `None` marks a SMILES that
  does not parse. The million-row workflow also times these APIs and
  `SmartsSet.get_matches_smiles` on one thread and on all cores, and checks
  their output row by row against the per-row worker.
- RDKit `EmbedParameters` `trackFailures`, `timeout` and
  `enableSequentialRandomSeeds` for RDKit-compatible embedding: Python
  `track_failures=True` makes `Mol.rdkit_embed` / `rdkit_embed_multiple_confs`
  return `(result, failures)` with RDKit's `GetFailureCounts()` per
  `EmbedFailureCauses` name; Rust `rdkit_embed_molecule_tracked` /
  `rdkit_embed_multiple_confs_tracked` and `RDKIT_EMBED_FAILURE_CAUSES`.
  Conformer seeds that overflow `(i + 1) * randomSeed` now use RDKit's folded
  hash in these functions instead of an error. Against RDKit 2026.09.3: failure
  counts identical on 782/782 RDKit.js 10k rows (seed 42), and 81/81
  four-conformer ensembles with sequential seeds (half with random
  coordinates) plus failure counts.
- Space-group table: `chematic_mol::space_group` / `chematic.space_group`
  map Hermann-Mauguin names (full, short, `P2(1)/c`, `R -3:H`), IT numbers
  and Hall symbols to the 530 International Tables settings plus 34 common
  extras, with operations generated from the Hall symbol. All 564 operation
  sets equal gemmi 0.7.5's; the 530 standard ones also equal spglib 2.8.0's.
  Names that fit several settings (unstated origin choice) are refused with
  the candidates listed. See `docs/reference/space-groups.md`.
- `cif_molecules` now fills the cell of a CIF that declares its space
  group but lists no operations (Hall symbol, else name, else a number with
  one standard setting; rhombohedral axes from the cell) instead of
  refusing it; `space_group_table = false` restores the refusal. New
  `parse_cif_periodic_structure_with_space_group` does the same for
  periodic structures, and `write_cif_periodic_structure_with_space_group`
  writes an asymmetric unit with its space-group name, Hall symbol and
  operation list.
- BigSMILES copolymers: `read_bigsmiles` / `AnnotatedMol.from_bigsmiles`
  convert a stochastic object with several repeat units into a `COP`
  S-group (`SUBTYPE RAN`) with one child `SRU` per unit, and
  `write_bigsmiles` / `to_bigsmiles` write such a molecule (or one read from
  a MOL block) back. RDKit 2026.09.3 reads the written V2000/V3000 blocks
  with the same S-groups, and its V3000 output converts back (10/10 cases).
- RDKit `EmbedParameters` `useRandomCoords`, `boxSizeMult`, `randNegEig`,
  `optimizerForceTol` and `basinThresh` for RDKit-compatible embedding:
  Python `Mol.rdkit_embed` / `rdkit_embed_multiple_confs` keyword arguments of
  the same names, Rust `RdkitEmbedExtraOptions` with
  `rdkit_embed_molecule_ext` / `rdkit_embed_multiple_confs_ext`. Random starts
  embed in four dimensions, run the fourth-dimension minimization and use
  `basinThresh = 1e8`, as RDKit does. Against RDKit 2026.09.3 (seed 42,
  RDKit.js 10k sample): 179/180 single embeddings within 0.01 Å (the miss is
  a salt whose two-fragment embedding already differs without random
  coordinates) and 40/40 three-conformer ensembles (seed 7).
- MCP tool `explain_smarts`: why a SMARTS pattern does or does not match a
  molecule, with the causing conditions, the target atoms and bonds where
  they fail, and alternative SMARTS re-checked with `smarts_match`. The match
  decision is `smarts_match`'s own (no aromaticity re-perception); on the 319
  explainer fixtures and 24 fixed feature cases (aromatic, Kekulé, ring,
  isotope, stereo, recursive) every decided case agrees with `smarts_match`.
- MCP tool `find_mcs_checked`: the `find_mcs` result plus `search_status`
  (`exhaustive`, `timed_out`, `resource_limited`), so a client can tell a
  proven maximum from the best candidate found before the 5-second or
  search-node limit, and an empty result with no common atom from one cut
  off before any candidate. `find_mcs`'s description now states that it may
  return such a candidate.
- `chematic_chem::smarts_stereo::stereo_determination`, Python
  `Mol.stereo_determination` and CLI `chematic stereo-determination`: does a
  chiral SMARTS match every, some or none of the stereoisomers a molecule
  with unassigned stereo stands for (RDKit `EnumerateStereoisomers`
  semantics); for "some", one matching and one non-matching isomer, the
  explanation of the miss and the input atoms to check. Same answer as RDKit
  2026.09.3 on 4,093 corpus cases.
- `chematic_smarts::compare_smarts_rewrite` / `SmartsRewrite`, Python
  `chematic.compare_smarts_rewrite`, CLI `chematic smarts-diff OLD NEW FILE`
  and WASM `compare_smarts_rewrite_json`: which molecules a SMARTS rewrite
  gains and loses, with counts and the smallest example of each direction
  explained by `explain_substructure`.
- Open Babel issue reproducer set: 92 conversion cases from 75 Open Babel
  issues with an RDKit-refereed runner
  (`validation/openbabel_issue_repros/`). chematic 90 preserved, 0 silent
  changes; Open Babel 3.2.1 77 preserved.
- Python `chematic.diff_molecules` / `chematic.convert_checked` and WASM
  `diff_molecules_json` / `convert_checked_json`: the aspect-by-aspect
  comparison and checked conversion from Rust.
- `chematic diff A B`: compare two files record by record (any readable
  formats) and list the differing aspects; exit 1 when any record differs.
- `chematic convert --checked` now works for every output format chematic
  can read back: each record is written, read back and compared; accepted
  records are written, with `--policy`, `--on-error stop|continue`,
  `--report` (JSON Lines), `--rejected` (source text of rejected records),
  `--checkpoint`/`--resume` and order-preserving `--jobs`. Exit status 0 /
  1 / 2 / 3 for all accepted / some rejected / argument error / I/O error.
  `--checked` alone with MOL2 output is unchanged.
- `chematic_mol::chem_diff::diff_molecules`: compare two molecules aspect
  by aspect (atoms, connectivity, bond orders, charges, hydrogens, isotopes,
  tetrahedral and double-bond stereo, atom maps) with statuses
  `preserved` / `normalized` / `inferred` / `unverified` / `lost` /
  `changed`, independent of atom order and spelling.
- `hub_convert_checked`: convert through the format hub and check every
  record by writing it alone, reading it back and comparing it with the
  source; `strict`, `allow_loss` and `report_only` policies, per-record
  reasons, and title / data-field / coordinate reports.
- `chematic validate` (CLI), `chematic.validate_sdf` (Python) and
  `chematic_mol::sdf_validate` (Rust): check every record of an SDF file
  (plain or gzip) and report accepted / accepted-with-warnings / rejected
  with issue codes (`malformed_record`, `invalid_valence`,
  `kekulization_failure`, ...), 1-based line and byte offset. Bad records
  never stop the run, memory does not grow with the record count, accepted
  and rejected records are written as their exact source text, runs can be
  checkpointed and resumed, and the CLI exits 0 / 1 / 2 / 3 for all
  accepted / some rejected / argument error / I/O error.
- SMARTS mismatch explanation (`chematic_smarts::explain_substructure`,
  `explain_smarts`): when a SMARTS query does not match, reports which
  query-atom and query-bond conditions block it. Each atom expression is
  split into its AND terms (element, aromaticity, bond order, H count,
  charge, chirality and E/Z bonds, ring terms, isotope, D/X/d, valence,
  hybridization, z/Z, recursive SMARTS); a query atom no target atom
  satisfies gets a per-term census, and dropping one, two or three terms at
  a time finds the smallest relaxations that match, with the values the
  target has there and a matching alternative query (`[C]` on benzene ->
  `[c]`). Recursive SMARTS are explained again at their root. Status is
  `matched`, `explained`, `unexplained`, `unsupported` or `limit_exceeded`
  (attempt limit and per-search visit budget). Every relaxed or alternative
  SMARTS in a report was re-parsed and searched again before it is shown.
  Plain-text summary and JSON. Ordinary matching is unchanged.
- Python `Mol.explain_substructure` / `Mol.explain_substructure_svg`
  (`SubstructureExplanation` with `status`, `summary`, `causes`, `to_dict`),
  CLI `chematic substructure SMILES SMARTS --explain`, WASM
  `explain_substructure_json` / `explain_substructure_svg`: the SMARTS
  mismatch explanation from every binding, one shared JSON document. The
  SVG draws atoms and bonds where a dropped condition failed in red and the
  rest of the embedding in green, with atom indices. See
  `docs/reference/smarts-explain.md`.
- `chematic_smarts::query_to_smarts`: writes any parsed SMARTS query back
  as SMARTS (all atom and bond primitives, `;`/`,`/`&`/`!` precedence,
  tetrahedral parity, ring closures, atom maps).

- New npm package `@kent-tokyo/chematic-lite` (crate `chematic-wasm-lite`,
  not on crates.io): a small browser build with SMILES parsing, canonical
  SMILES, SMARTS search (single pattern and `SmartsSet`), ECFP4/MACCS and
  Tanimoto, common descriptors and 2D SVG depiction. Each function gives the
  same result as the full package's (checked in CI). The `.wasm` is about
  0.75 MB gzipped against 4.8 MB for the full package; on a 10 Mbps
  connection in headless Chromium the first SMARTS result appears after
  about 0.8 s instead of 3.9 s.

- RDKit 2027.03 preview (opt-in): `chematic_smiles::rdkit::RdkitRelease`
  with `with_rdkit_release`, `rdkit_smiles_for_release` and
  `rdkit_canonical_smiles_for_release`. `Rdkit2027_03Preview` reproduces
  behaviour merged on RDKit's development branch (commit 96606885):
  sp2 sulfonium/selenonium centers keep their tetrahedral tags, and ring
  stereo is ranked from current neighbour ranks so canonical SMILES
  round-trip. The default stays RDKit 2026.09. A workflow builds RDKit at
  that commit and compares (`rdkit-2027-03-preview-oracle.yml`).
- `chematic_mol::cif_molecules` (Rust, feature `crystal`) and Python
  `chematic.cif_molecules(text)`: complete, symmetry-distinct molecules from a
  crystal CIF. Applies the symmetry operations listed in the file, bonds
  atoms across cell boundaries, keeps the major disorder part, merges
  symmetry-generated rows that a file lists again, reports polymeric /
  framework components separately with their dimensionality, and gives each
  molecule its copies per cell. Metal contacts are dative bonds with the
  metal charged per anionic donor; oxoanions, halide ligands and O/N with
  unlocated hydrogens are settled instead of left as radicals; overlapping
  partial-occupancy sites the disorder tags leave unresolved (untagged
  alternatives, groups split across assemblies, disorder across a symmetry
  element) keep one alternative. Development set (101 PyXtal/CrystaLattE
  CIFs): moiety formulas equal in 31 of 32 checkable files (the other file's
  moiety formula is wrong), Open Babel 3.1.1 in 24. A pre-registered COD
  unseen-set check is in
  `benchmarks/2026-12-10-cif-molecules-cod-holdout/PROTOCOL.md`.
- `MmcifStructure` (Python) / `MmcifMacromolecule::select` (Rust): parse an
  mmCIF file once and select atoms by molecule kind (polymer, ligand,
  water, metal, branched), polymer type (protein, DNA, RNA), author or
  label chain, residue range, component, atom name, element, model and
  alternate location. Selections are sets of source atom rows with union,
  intersection and difference, and `contacts` finds the nearest pair per
  neighboring residue (same result as `mmcif_residue_contacts` for one
  residue). Reusing the parsed structure makes a repeated 1AKE ligand
  contact query about 10x faster than re-parsing.
- `MmcifStructure.environments` (Python) / `MmcifMacromolecule::environments`
  (Rust): a selection and the residues around it, in a deposited model or
  a reconstructed biological assembly, with one result per copy of the
  selection (each biotin of the 1STP tetramer separately). Waters and
  metal ions can be left out, whole residues or only close atoms kept, and
  each result carries copy coordinates, nearest pairs, secondary-structure
  ranges and the deposited connections (bonds, disulfides, metal
  coordination) that it contains or cuts.
- `MmcifStructure.to_mmcif` / `to_pdb` (Python) and
  `MmcifMacromolecule::export_selection` / `export_environment` (Rust):
  write a selection or an environment as mmCIF that keeps label and author
  identifiers, alternate locations and connections between written atoms,
  or as checked PDB records that refuse identifiers PDB cannot hold. A loss
  report lists cut connections, partial residues, renamed assembly copies
  and omitted metadata.
- `MmcifStructure.ligand_sdf` (Python) / `MmcifStructure::ligand_sdf`
  (Rust): one observed CCD ligand as an SDF record with deposited
  coordinates, unobserved hydrogens left out and source rows in SD
  properties. `MmcifStructure.to_json` / `environments_json` (Python) and
  `MmcifMacromolecule::selection_json` / `environment_json` (Rust) write
  selections and environments as JSON (`chematic.mmcif-environment/1`).

- Standard IUPAC InChI in WASM: the `native-inchi` feature of
  `chematic-inchi` now builds for `wasm32-unknown-unknown` (the InChI 1.07.5
  sources are compiled with clang against a bundled C library shim), and
  `chematic-wasm` gains the `standard-inchi` feature (on in the npm package):
  `standard_inchi_from_smiles`, `standard_inchikey_from_smiles`,
  `MolHandle.to_standard_inchi` / `to_standard_inchikey`, and `inchi` /
  `inchikey` output from `convert_formats`. Same strings as the native build on
  19,999 molecules; the WASM module grows by about 0.8 MB (0.3 MB gzipped).

- `scripts/benchmarks/bench_toolkit_landscape.py` and the
  `toolkit-landscape.yml` workflow: chematic, RDKit 2026.9.3, Open Babel
  3.2.1, Indigo 1.49.0, CDK 2.14.1, FPSim2 and chemfp on one runner and one
  ChEMBL 36 sample (parse, canonical SMILES, InChI, ECFP4, descriptors,
  substructure, SDF read/write, standardization, MCS, similarity on 1M and
  50k rows, 3D embed + MMFF, 4-thread batch APIs).
- `run_reactants_unique_with_diagnostics` (and the `PreparedReaction`
  method): like `run_reactants_with_diagnostics`, but skips matches that a
  symmetry of the reactants and of the template makes redundant, so each
  distinct product set is built once (the set of distinct products is
  unchanged). `chematic_smiles::canonical_search::MoleculeSymmetry` exposes the exact
  automorphism check it uses (#1856).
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
  `find_brics_bonds` / `break_brics_bonds` match on the RDKit-parity aromatic
  view, so Kekulé-drawn rings are cut as in RDKit (the input is not
  modified), and `break_brics_bonds` without explicit bonds uses
  `FragmentOnBRICSBonds` labels (most specific rule first). NCI 4,991 rows:
  0 differences from RDKit 2026.09.3 on both lanes (was 2,274 / 2,280).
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
  the energy-first ensemble is reordered so that the conformer standing for
  the largest Boltzmann-weighted neighbourhood (kT 1 kcal/mol, 1 Å; the pick
  itself or the kept conformer that pruned it) comes first and the rest keep
  energy order. The set of conformers is the energy-first one, so top-10 is
  unchanged by construction. See `benchmarks/2026-12-09-3d-top1-basin/` and
  `benchmarks/2026-12-10-3d-pdb-holdout-v6/`.

- Trajectory files of any size: `chematic_trajectory::stream` with
  `FrameReader` (sequential, any reader), `IndexedTrajectory` (random access
  by frame number, one offset per frame), `ChunkedReader` (frames from byte
  chunks as they arrive) and `read_single_frame`; none has a byte limit.
  Python `TrajectoryReader(path)` (`len`, `reader[i]`, slices, iteration;
  frames as numpy arrays) and WASM `TrajectoryChunkReader` +
  `read_trajectory_frame` (`Blob.stream()` / `Blob.slice()`), beyond the
  256 MiB whole-buffer `read_trajectory`.
- `chematic_smiles::rdkit::rdkit_num_atoms_approx_rings`: the RDKit atom
  count also for Kekulé inputs whose ring system makes RDKit fall back to its
  approximate ring finder (the 3 PubChem bis-strapped porphyrins that
  `rdkit_num_atoms` refused). Python `Mol.rdkit_num_atoms()` uses it; aromatic
  inputs on such ring systems still raise.

### Changed
- MCS from Python and WASM: when `timeout_ms` / `timeoutMs` is given and no
  node limit is, the timeout alone bounds the search, as in RDKit `FindMCS`.
  Before, the default one-million-node cap stopped hard pairs after 0.2-0.5 s
  with a `resource_limit` error long before the timeout. On the 200 ChEMBL
  pairs of the toolkit-landscape aligned MCS lane, the 3 pairs only RDKit
  finished now finish in 0.4-1.8 s with RDKit's atom and bond counts (RDKit
  1.8-9.8 s), and 5 more pairs that neither finished before now finish
  under the 10 s timeout. An explicit `max_search_nodes` still applies.

- IUPAC names cover many more structures (#1907): a general namer, used
  when the specific ones refuse, handles one benzene ring plus saturated
  chains with acid, amide, alcohol and amine parents, compound prefixes
  (`2-methylpropyl`, `propan-2-yl`, `tert-butyl`, `2-aminoethyl`,
  `4-(2-methylpropyl)phenyl`, `acetyloxy`, alkoxy, phenoxy, acyl, carboxy,
  carbamoyl), N-substituted amides, esters with any alkyl/aryl part, urea and
  1:1 salts (`sodium acetate`, `potassium chloride`). Of the 30 common
  molecules in #1907, 22 are named (was 14); aspirin is
  `2-(acetyloxy)benzoic acid`, ibuprofen
  `2-[4-(2-methylpropyl)phenyl]propanoic acid`, paracetamol
  `N-(4-hydroxyphenyl)acetamide`, dopamine
  `4-(2-aminoethyl)benzene-1,2-diol`, alanine `(S)-2-aminopropanoic acid`.
  On 29k corpus molecules 544 are named (was 434) and 538 of them parse back
  with OPSIN 2.8 to the same standard InChI (was about 170).
- IUPAC names refuse what they used to misname: isotopes, radicals, dummy
  atoms, charged single molecules (`[O-]c1ccccc1` was `phenol`), atoms above
  their standard valence, branched ester alcohol parts (`hexyl acetate` for a
  branched hexyl), 10-membered aromatic rings (`naphthalene`) and diazines
  other than pyrimidine (now `pyrazine` / `pyridazine`).
- IUPAC names: `iupac_name_stereo` writes E/Z descriptors for
  stereogenic double bonds (`(E)-but-2-ene`), and the unsubstituted C1/C2
  acids and their derivatives use the IUPAC 2013 retained preferred names
  (`acetic acid`, `methyl acetate`, `acetamide`, `acetonitrile`,
  `formic acid`, `formonitrile`) instead of `ethanoic acid` etc. The WASM
  `MolHandle` gains `iupac_name_stereo()` (#1907).
- SMARTS `[R<n>]` with n >= 1 now counts the rings an atom is in over the
  relevant cycles (the union of all minimum cycle bases), the ring list RDKit
  2026.09 uses, instead of one SSSR. Results change only where the SSSR has
  equally small alternatives (macrocycles joining fused systems, cages such
  as adamantane). On the rdkit-js 10k corpus the 43 `R<n>` patterns of RDKit's
  data files now give the same 11,351 molecule/pattern hits as RDKit
  2026.09.3 (previously 1 missing, 17 extra). `[R]`, `[!R]` and `[R0]` are
  unchanged. Past 4,096 relevant cycles the count falls back to the SSSR.

- WASM: `smarts_match_atoms`, `smarts_match_atoms_with_chirality`,
  `match_smarts_smiles` and `smarts_match_atoms_with_config` (when
  `useIsotopes` is not given) now check isotopes in the query, as RDKit and
  chematic's Rust and Python APIs already did: `[13C]` no longer matches an
  unlabelled carbon. Pass `{"useIsotopes": false}` to
  `smarts_match_atoms_with_config` for the previous behaviour.

- Bond perception from coordinates (format hub, e.g. `convert(xyz, "xyz",
  "smi")`) places formal charges better. A stated total charge, from the new
  Python `convert(..., total_charge=)` argument or an XYZ comment line's
  `charge=<int>` / `total_charge=<int>` key, now also makes onium centres
  (pyridinium, iminium, oxonium, sulfonium) when the charge is positive, and
  the centre N of azides, diazo groups and isonitriles is written
  charge-separated (`N=[N+]=[N-]`, `[C-]#[N+]`) instead of leaving a radical.
  On RDKit ETKDG geometries of rdkit-js 10k rows 5000-6999 (not used while
  developing), charged molecules given their total charge now come back as
  the input structure in 213 of 224 cases (169 before; the rest are metal
  complexes and a bicyclic disulfonium); neutral molecules are unchanged
  (1,723 of 1,724).

- XTC decoding is about 2.4x faster (bit reader loads an 8-byte window;
  packed integers use 64-bit arithmetic when they fit). Output is unchanged.
- The pure-Rust, non-standard InChI (`chematic_inchi::inchi`, Python
  `Mol.inchi`, WASM `inchi_from_smiles` / `MolHandle.to_inchi`, MCP) now
  starts with the non-standard marker `InChI=1/` instead of `InChI=1S/`, and
  its InChIKey-shaped identifier ends its second block with `NA` instead of
  hash characters, so it cannot be mistaken for standard IUPAC output. The
  values never matched standard InChI/InChIKey (for example caffeine); use
  `standard_inchi` / `standard_inchikey` (native builds, and WASM from this
  release) for IUPAC output. Stored values convert without the structures
  (prefix `InChI=1S/` -> `InChI=1/`; key characters 24-25 -> `NA`); see
  [InChI migration](docs/reference/inchi-migration.md).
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

### Fixed

- RDKit-compatible ETKDG on multi-fragment molecules (salts, mixtures) now
  matches RDKit 2026.09.3: each fragment's ring list is the sorted relevant
  cycles of the standalone fragment, as RDKit recomputes it on every
  `getMolFrags` piece, instead of the legacy symmetrized SSSR order that fed
  ETKDG's flat-ring torsions. Seeded coordinates (seed 42) within 0.01 Å on
  the RDKit.js 10k multi-fragment rows: 77/136 -> 136/136.
- `chem_diff`: a flipped stereocentre that CIP does not label (sulfoxide
  S, phosphorus, N+) was reported as `inferred`, so `--policy strict`
  accepted it; `@` and `@@` now count as one mark each and the flip is
  `changed`.
- A bare `[K]` or `[Na]` written to a molfile now carries an explicit zero
  valence; CTfile readers (chematic and RDKit) read it back as `[KH]`.
- `convert --checked` refuses reaction formats (rsmi, rxn, cmlr, rinchi)
  instead of writing an inconsistent reaction file.
- 3D structures converted through the format hub keep their stereo and
  charges (found with checked conversion on 1,500 PDB ligands; SDF, MOL2,
  MRV, CDXML and CDX now 300/300 on each set):
  - A 3D-only MRV record (x3/y3/z3, no 2D coordinates) now reads its
    stereocentres and alkene geometry from the conformer, as the MOL reader
    does for a 3D block. Before, 3D MRV lost most stereo (170/300).
  - A 3D MOL/SDF block that also carries wedges now takes alkene E/Z from
    the conformer instead of the XY projection (as RDKit does); 2 PDB
    ligands of 2,000 read differently from RDKit 2026.09.3 before, 0 now.
  - MOL2 formal charges written in `UNITY_ATOM_ATTR` (e.g. a sulfur anion)
    are kept when the RDKit-compatible MOL2 interpretation is used.
  - CDXML/CDX output from 3D input is laid out as a 2D drawing instead of
    projecting the conformer, whose XY shadow could leave wedges ambiguous
    (3-4% of PDB ligands lost or changed a stereocentre).

- SMILES written from a MOL/CDXML/CDX drawing: a wedge drawn from a
  stereocentre to an alkene carbon is no longer printed as an E/Z `/` `\`
  marker beside the direction perceived from the drawing. It could
  contradict that direction, and readers then dropped or inverted the
  double bond's E/Z. On the rdkit-js 10k corpus, SMILES → MOL/CDXML → SMILES
  of the stereo molecules: 23 of 3,374 differed from RDKit, now 0.
- MOL/CDXML/CDX drawings written from SMILES: a stereocentre with three
  neighbours and an implicit H is no longer wedged on the stem of a T (its
  other two bonds drawn opposite each other). Such a drawing does not decide
  the configuration (IUPAC 2006 ST-1.2): Open Babel and CDK read the
  enantiomer of what RDKit reads. One of the opposite bonds is wedged instead.
- MOL V3000 reader: Se, As, Si, Sn, Na and K atoms without a `VAL=` field
  now get their implicit hydrogens from the CTfile default valence, as the
  V2000 reader already did (benzeneselenol `[SeH]c1ccccc1` read back as
  `[Se]c1ccccc1`, a different molecule).
- MOL V2000/V3000: a wiggly single bond (stereo 4 / `CFG=2`) is kept on
  read and written again instead of becoming a plain bond, and wedge
  selection never reuses it for a neighbouring stereocenter (as RDKit
  2027.03 does).
- `Molecule::fragments` / `fragments_with_source_atoms` (and Python
  `Mol.fragments`, `rdkit_largest_fragment`, fragment parents) rebuilt each
  fragment from bare atoms and bonds, dropping the chirality neighbour
  order, double-bond directions, atropisomers and enhanced stereo groups:
  ring stereocentres could come back inverted (986 of 4,999 ChEMBL
  molecules changed canonical SMILES when split and rejoined). Fragments
  are now cut out with the atom-deletion path, which remaps all stereo and
  labels; splitting is also faster (10,001 fragments: 183 ms -> 26 ms).
  Found by the new algebraic round-trip property tests
  (`crates/chematic-chem/tests/algebraic_round_trip_laws.rs`: atom
  reordering, SMILES write/re-parse, add/remove hydrogens and fragment
  split/rejoin all leave the canonical SMILES unchanged, on ChEMBL 4,999
  and NCI 5k).

- MOL2 output of a 2D drawing: when the free angles around an atom tie
  (three neighbours 120° apart), the added hydrogen now always goes into the
  first gap. Before, the last bits of the platform's `atan2` decided, so the
  Python wheel / CLI and WASM placed it differently and read it back with
  different stereo (`[P@TB5]` vs `[P@TB2]` for `CNC(=N)NCCCC(N)[PH](=O)O`).

### Validation

- Standard InChI / InChIKey for the 30 common molecules of #1906 match
  RDKit 2026.09.3 (IUPAC InChI 1.07) 30/30; the pure-Rust approximation is
  checked to keep its non-standard `InChI=1/` prefix.
- Lean 4 (`formal/graph`): the bond and two-bond-path bits a
  `PreparedQuery` requires are proved never to reject a target the query
  embeds in (queries without parallel bonds; any atom order or path
  direction). The bits Rust builds equal the Lean reference on 300,054
  generated and 7,000 ChEMBL query/target pairs, and a screen that reads
  target paths in one direction only is caught. No behaviour change.
- Lean 4 (`formal/graph`): an exhaustive reference for SMARTS matches with
  single, double, any and unspecified bonds is proved to answer yes exactly
  when a valid atom assignment exists. On 300,051 queries (≤ 4 atoms) and
  targets (≤ 6 atoms) the plain, perceived and prepared matchers have 0 false
  positives and 0 false negatives against it.
- Lean 4 (`formal/graph`): ring membership (`[R]`) is specified as "a simple
  cycle passes through the atom" with a proved decision procedure. `[R]` and
  `[!R]` agree with it on every atom of 300,042 generated graphs and 3,256
  ChEMBL molecules; a 2-core implementation, which also counts a chain
  joining two rings, is caught.
- 3D holdout v6 (pre-registered, 300 PDB ligands released 2021H1, three
  seeds, RDKit 2026.09.3): the basin first pick passed every rule (top-1 290
  vs 282 energy first, top-5/top-10 equal at 479/520). The gain is about 1 %
  and one seed is behind, so 3D stays reported as RDKit parity
  (`benchmarks/2026-12-10-3d-pdb-holdout-v6/`).
- Trajectory real files (pre-registered, 20 MDAnalysisTests XTC/TRR/DCD
  files vs MDAnalysis 2.11.0 and mdtraj 1.11.2): 18 read alike by default;
  the other two DCDs are refused until their cell convention is named, then
  agree (`benchmarks/2026-12-10-trajectory-real-files/`).
- The published 1.3.4 WASM package gives the same results as Node in Safari
  on macOS (`validation/results/safari-published-wasm-2026-12-10/`).
- Standard InChI in WASM: identical to the native build on 19,999 molecules
  (`validation/results/wasm-standard-inchi-2026-12-10/`); the wheel, CLI and
  WASM run the same lane in CI.
- Toolkit landscape (one million ChEMBL molecules, one GitHub Linux runner):
  SMARTS hits are now compared row by row (every RDKit hit is also a
  chematic hit; the few extra chematic rows come from 5 molecules RDKit's
  parser refuses), and an MCS lane with RDKit `FindMCS` settings on both
  sides gives identical atom and bond counts on all 171 pairs both finish.
  Similarity was re-run with x86-64-v2 builds; those rows are reported for
  the published wheels after the next release
  (`benchmarks/2026-12-09-toolkit-landscape/`).
- `sdf-validate-million.yml`: runs `chematic validate` over one million
  PubChem SDF records with injected damaged records, compares accept/reject
  with RDKit's `ForwardSDMolSupplier`, and checks that the accepted and
  rejected outputs rebuild the input byte for byte (SHA-256).
- Pre-registered protocols (no results yet): isomer identity and conversion
  against tool-independent truth (`benchmarks/2026-12-10-isomer-conversion-truth/`,
  amendments up to 4) and the COD unseen set v2 for `cif_molecules`
  (`benchmarks/2026-12-10-cif-molecules-cod-holdout-v2/`, with per-file
  time and memory limits).

### Security

- Release workflow: the GitHub Release now carries a signed build-provenance
  attestation (Sigstore bundle) for its metadata file.
- CI: every PyPI install is hash-pinned, npm installs use lockfiles, the
  committed demo WASM binary was removed (built in CI instead), and the
  auxiliary lockfiles moved past RUSTSEC-2026-0649/0650/0659. None of this
  changes the published crates or packages.

### Documentation

- `GOVERNANCE.md`, `ARCHITECTURE.md` and a pull-request template; the test
  policy for contributions and the enforced 98.5 % coverage floor are stated
  in `CONTRIBUTING.md`.
- `ROADMAP.md` states the project direction (RDKit-compatible defaults,
  original methods as scoped opt-in additions) and the structural-biology
  plan (selection, local extraction and writing of mmCIF complexes); its
  three phases are marked done.
- README (en/ja/zh), the PyPI README and the documentation home list the
  new data checks (`chematic validate`, `convert --checked`, `chematic
  diff`, SMARTS explanation), `cif_molecules`, the mmCIF selection APIs and
  `@kent-tokyo/chematic-lite`; the documentation home states the current
  98.5 % coverage floor.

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
