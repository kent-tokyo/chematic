# Changelog

This file summarizes user-visible changes. Exact validation and performance claims belong to dated records tied to the artifact, corpus, comparator, options and host.

Older notes are preserved in the [v1.0.42–v1.1.9 archive](docs/archive/changelog-v1.0.42-through-v1.1.9.md) and [earlier archive](docs/archive/changelog-through-v1.0.41.md). Tagged releases and [GitHub Releases](https://github.com/kent-tokyo/chematic/releases) retain publication history.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and public releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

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
  multi-fragment salts. CIP P/M labels are not done yet.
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

### Fixed

- Conversion hub: stereo in the 2D drawing formats. CML now carries
  `atomParity` and `bondStereo` (C/T, and W/H wedges on a drawing), written
  and read in Open Babel's convention, aromatic rings written Kekulé; MRV
  and KET get wedges and mark undeclared double bonds "either" (MRV
  `conventionValue="3"`, KET stereo 3), and read them back. 400 drug-like
  SMILES written and read back (RDKit for MRV, Open Babel for CML): CML 6
  -> 399 (Open Babel's own CML: 327), MRV 324 -> 400.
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

## [1.2.9] - 2026-11-29

### Added

- Python `chematic.AnnotatedMol` and WASM `AnnotatedMolHandle` expose the
  metadata-preserving edit API; edits return a new object plus old-to-new
  index maps and dropped S-groups.

### Security

- SMILES writing no longer overflows the native stack on graphs the parser
  accepts ([GHSA-54g7-x72h-p42v](https://github.com/kent-tokyo/chematic/security/advisories/GHSA-54g7-x72h-p42v),
  CWE-674). `write`, `write_with_atom_order`, `random_smiles` and
  `write_cxsmiles` recursed once per atom along the DFS path, so a long chain
  (e.g. `"C".repeat(20_000)`, a few kilobytes) aborted the process; the
  canonical writer, its automorphism backtracker and the individualize-refine
  search (`canonical_smiles`, `C.C.C...`) had the same per-atom recursion.
  All of these walks now use explicit stacks: 100,000-atom inputs (the parser
  maximum) are written on a 256 KiB thread stack. Output is byte-identical to
  1.2.8 (checked on 7 corpora, ~40k molecules). Reported by electrosenpai.
- The plain writer's ring-closure label counter is `u32` (was `u16`): more
  than 65,535 ring closures in one call no longer panic in debug builds or
  wrap to reused labels in release builds.

### Added

- 3D: per-conformer outcomes for the checked ensembles. Status `1` and `-1`
  each have two meanings, so `status` alone cannot tell an unminimized
  embedding from an unconverged minimization. New Python
  `etkdg_embed_multiple_confs_mmff_corrected_report` and
  `etkdg_embed_multiple_confs_mixed_checked_report` return a dict whose
  rows carry `outcome` (`converged`, `not_converged`, `line_search_failed`,
  `embedded_retained`, `mmff_unavailable`), `minimized` and an `energy` that
  is `None` only when MMFF94 could not be set up; they never warn or raise
  for MMFF94 setup failure. Rust: `CheckedConformerOutcome`,
  `CheckedEnsembleReport`,
  `etkdg_embed_multiple_confs_mmff_corrected_report` and
  `etkdg_embed_multiple_confs_mixed_checked_report`. Coordinates, statuses
  and energies equal the existing calls. See the
  [migration note](docs/reference/checked-conformer-ensembles.md#migrating-from-127)
  for the 1.2.8 default change.

### Changed

- 3D: the `RuntimeWarning` from `etkdg_embed_multiple_confs_mmff_corrected`
  for unavailable MMFF94 now says the rows are not MMFF minima and names
  `mmff_unavailable="error"` and the report method.

### Fixed

- Tautomer enumeration moves H from carbon onto an imine nitrogen
  (`C-C=N` to `C=C-N(H)`) only when that nitrogen already has an H or an aryl
  group, as RDKit's "aliphatic imine" transform does. Oximes no longer yield
  an N-hydroxy enamine and N-alkyl imines no longer yield enamines, so
  `TautomerQuery("CC=NO")` stops matching nitroalkenes: 0 TautomerQuery
  mismatches against RDKit 2026.09.2 on the ChEMBL and NCI lanes (was 1 and
  6). `canonical_tautomer` is unchanged.

- MMFF94 typing no longer types a five- or six-connected phosphorus or
  sulfur (PF₅, PCl₅, PF₆⁻, SF₆, SF₅R, OSF₄). It now returns a typed
  `NumericTypeError`, as RDKit's `MMFFHasAllMoleculeParams` is false for
  them, so `refine_mmff94_with_explicit_hydrogens` and the strict MMFF94
  policy return `Err` instead of distorting the trigonal bipyramid or
  octahedron from `generate_coords_etkdg`; callers that fall back to UFF on
  `Err` keep the VSEPR shape. SF₄ and SiF₆²⁻/SiF₅⁻ stay typed, as in RDKit
  (#1375).
- Exhaustive MCS (atom objective) could return a mapping smaller than the
  true maximum, and the size could depend on input atom order: a frontier
  atom was excluded for the rest of a branch after one failed attachment,
  although under non-induced matching it can still join through a later
  atom. Only the tried edges are now excluded (#1371). The Lean 4
  specification and differential test for graph edits and MCS report no
  mismatches on random graph pairs (#1372).

## [1.2.8] - 2026-11-29

### Added

- `chematic_core::annotated::AnnotatedMolecule`: a metadata-preserving edit
  API. Renumbering, atom/bond deletion, sub-graph extraction, fragment
  insertion and atom replacement keep molecule/atom/bond properties,
  2D/3D conformers, S-groups, source references and all graph stereo
  metadata; identity permutations are no-ops (RDKit `RenumberAtoms` drops
  molecule properties and S-groups). S-groups are removed only when all their
  members are, and that is reported. Edits are failure-atomic. Graph-only
  primitives `Molecule::retain_atoms`, `Molecule::append_molecule` and
  `Molecule::with_atom_replaced` return an `EditIndexMap`. See
  [metadata-preserving edits](docs/reference/metadata-preserving-edits.md).
- `useChirality=True` for molecule-query substructure search and edits:
  `chematic_smarts::substruct_matches_mol_chiral` / `MolStereo`,
  `chematic_chem::substruct_edit::{rdkit_mol_stereo,
  substruct_matches_mol_with_chirality, *_with_chirality}`,
  `SubstructLibrary::get_matches_with_chirality`, Python `use_chirality=` on
  `mol_substruct_matches`, `has_mol_substruct`, the edits and
  `SubstructLibrary`, and `rdkit_compat` `useChirality` (no longer
  `NotImplementedError`). Tetrahedral and E/Z stereo are compared after the
  embedding as in RDKit's final check, counting only stereo RDKit's
  `MolFromSmiles` keeps; 0 mismatches in 310,149 ordered comparisons with
  RDKit 2026.09.2 (see
  [substructure queries and edits](docs/reference/substructure-edits.md)).
- Tautomer rule 45 `oxime-nitroso` (`TautomerRuleId::OximeNitroso`):
  enumeration reaches the nitroso tautomer of an oxime, as RDKit does.
  `TautomerQuery` mismatches against RDKit on the NCI fixture drop from 33 to 6.

### Changed

- 3D: Python `etkdg_embed_multiple_confs_mmff_corrected` no longer raises when
  MMFF94 cannot be set up (for example untyped Co, B, Hg or Zn). By default
  (`mmff_unavailable="coordinates"`) it returns the stereo-checked embedded
  coordinates with status `-1` and `nan` energy and emits a `RuntimeWarning`
  naming the force-field error, like RDKit `MMFFOptimizeMolecule` returning
  `-1`. `mmff_unavailable="error"` keeps the previous `ValueError`. Results for
  MMFF-typable molecules are unchanged. New Rust API
  `chematic_3d::rdkit_embed::etkdg_embed_multiple_confs_mmff_corrected_with_fallback`
  returns the same rows with `CheckedEnsembleDiagnostics`. The four
  MMFF-untyped rows refused in the 2026-11-28 published 3D lane now return
  status `-1` coordinates.

- `rdkit_compat` `GetSubstructMatches` takes RDKit's keyword order
  (`uniquify`, `useChirality`, `maxMatches`); a third positional argument is
  now `useChirality`.

### Fixed

- MCS: an `Exhaustive` result could be smaller than the true maximum common
  substructure, and depend on which input came first. The atom-objective
  search excluded a frontier atom for the rest of a branch after trying to
  attach it to the current mapping, although with non-induced matching it can
  still join later through another atom. It now excludes only the tried edges
  and prunes with the atoms still reachable. On 1,778 consecutive ChEMBL
  accuracy-corpus pairs (≤30 heavy atoms) 4 pairs gave a smaller exhaustive
  result in one order; none do now. Found by the Lean differential test in
  `formal/graph`. Cost: search-node counts stay about the same; the
  reachability check runs on a bitset with undo stacks, so that pair set
  (7 MCS runs per pair) takes about 1.24x as long on one cloud core
  (64 s to 79 s).

- 2D SVG/EPS depiction: highlighted bonds (`highlight_bonds`, WASM
  `smiles_to_svg_highlighted` / `DepictOptions.set_highlight_bonds`) keep their
  double, triple, aromatic and wedge drawing and use the requested
  `highlight_color` as a wide semi-transparent underlay (SVG
  `class="bond-highlight"`), instead of being replaced by a fixed orange
  single line. With the default yellow highlight color the underlay stays
  `#FF8C00` (#1362).
- Release channel records for v1.2.1 and v1.2.3 to v1.2.7 now hold the
  verified published state (crates.io checksums and source commit, npm
  integrity, PyPI digests, docs.rs, GitHub Release, site deployment) instead of
  their pre-publication placeholders; `scripts/release/verify_published_channels.py`
  produces the registry part of the record.

## [1.2.7] - 2026-11-29

### Added

- Depiction: atom-label text colors independent of highlights (#1327).
  `LabelColors` (`by_element`, `by_atom`; per-atom wins) with
  `render_svg_with_label_colors` / `render_eps_with_label_colors`, and
  `LabelColors::accessible(LabelPaletteTheme::{Light, Dark})` presets checked
  at >= 4.5:1 on `#FFFFFF` / `#0E2231`. WASM `DepictOptions` gains
  `set_element_label_color`, `set_atom_label_color`,
  `use_accessible_label_palette`, `clear_label_colors`. Defaults,
  `RenderOptions` and `set_atom_color` (highlight) are unchanged.

- CDXML / CTfile: generic query atoms `A`, `AH`, `Q`, `QH`, `X`, `XH`, `M`,
  `MH` are kept as `chematic_core::GenericLabel`s on wildcard atoms
  (`Molecule::generic_label`, `set_generic_label`, `wildcard_label`) instead
  of collapsing to `*` (#1331). Strict `parse_cdxml_all` now accepts them
  (ChemDraw's lower-case `a` reads as `A`); `write_cdxml` writes them back,
  and the V2000/V3000 readers and writers use the matching query symbols.
  `chematic_smarts::generic_label_query` / `query_from_molecule` give them
  query meaning (a `Q` atom does not match carbon). The tolerant CDXML
  diagnostic `generic_query_atom_as_wildcard` is gone; unknown labels still
  fail strictly and report `unrecognized_generic_label` in tolerant mode.

- Molecule-as-query substructure matching with RDKit `Atom::Match` /
  `Bond::Match` semantics (`chematic_smarts::substruct_matches_mol`, Python
  `mol_substruct_matches` / `has_mol_substruct`), and RDKit-style
  `delete_substructs`, `replace_substructs` and `replace_sidechains` in Rust
  (`chematic_chem::substruct_edit`) and Python. `rdkit_compat` gains
  `DeleteSubstructs`, `ReplaceSubstructs` and `ReplaceSidechains`. See
  [substructure queries and edits](docs/reference/substructure-edits.md).
- `SubstructLibrary` (RDKit Pattern-fingerprint screened search over a
  molecule collection) and `TautomerQuery` (tautomer-insensitive molecule
  queries) in Rust (`chematic_chem::substruct_library`) and Python.

### Fixed

- `mmff94_charges_typed`: bond-charge increments written with the higher
  type first (C–H, N–H, S–H, aryl C–O/F/Cl/Br/I, O–P, furan O–C) were never
  looked up and contributed 0. Lookups now read either orientation, so these
  bonds polarize as tabulated; the duplicated thiophene S–C row was dropped so
  the pair stays antisymmetric.
- Depiction: with explicit width and height, an opaque SVG background now
  fills the whole viewport instead of leaving transparent letterbox margins
  (#1328). The viewBox is widened to the viewport's aspect ratio; geometry is
  not stretched and auto-sized output is unchanged.

- `rdkit_compat` `Mol.HasSubstructMatch` / `GetSubstructMatches` with a `Mol`
  query now use molecule-query semantics and report atoms in query-atom order,
  instead of matching the query's SMILES as SMARTS.

## [1.2.6] - 2026-11-28

### Added

- `stereo_depiction::with_stereo_depiction_on` draws a molecule's stereo on
  caller-supplied coordinates (for example a file's own drawing): one wedge or
  hash per tetrahedral centre, chosen and checked on those coordinates, as the
  MOL writers do. A centre whose wedge was on a hydrogen that
  `remove_hydrogens` dropped is drawn with a wedge again.

- Python 3D diagnostics and opt-in checked methods (#1304):
  `Mol.stereo_3d_diagnostics` and `Mol.repair_stereo_3d` report and repair
  declared stereo on 3D coordinates; `Mol.square_planar_geometry_diagnostics`
  and the `rdkit_embed_square_planar*` methods measure and embed declared
  `@SP` centres; `generate_conformers_timed` keeps completed conformers when a
  time budget expires; prepared MMFF94/UFF fields gain
  `minimize_with_timeout_`; and
  `etkdg_embed_multiple_confs_mixed_checked_with_fallback` /
  `_diagnostics` report per-attempt rejection reasons. See the
  [stereo diagnostics](docs/reference/stereo-3d-diagnostics.md),
  [square-planar](docs/reference/square-planar-geometry.md) and
  [checked ensemble](docs/reference/checked-conformer-ensembles.md) guides.

- `parse_cdxml_all_with_report` reads a CDXML document and returns the
  molecules together with the expanded ChemDraw abbreviations (node id, label
  such as `Boc`, and their atoms) and diagnostics. Unlike `parse_cdxml_all`,
  it keeps the rest of the document when it meets a feature a `Molecule`
  cannot represent: generic labels such as `A`, `Q`, `X` and `M` become
  wildcard atoms, and bonds such as `hydrogen` are dropped, each with a
  diagnostic. `parse_cdxml_all` still refuses these.

### Fixed

- The MOL V3000 reader reports an atom `RGROUPS=(` list without its closing
  `)` as an error. It used to read the unterminated list as if it were closed.

- The CDXML reader expands ChemDraw abbreviations (`NodeType="Nickname"` and
  `"Fragment"`, for example Boc, Ph, OTBS and template-library structures)
  instead of failing with `unknown atom ref`. Outer bonds are rewired through
  each `ExternalConnectionPoint`, following `BondOrdering` when there are
  several. An abbreviation that cannot be attached is a typed error naming it
  (`CdxmlError::unexpandable_abbreviation`).

- The CDXML reader accepts ChemDraw query bond orders `any`, `1 1.5`, `2 1.5`
  and `1 2` as the matching query bonds, and the CDXML writer writes them back.

- The CDXML writer writes hashed wedges as directional `WedgedHashBegin`
  instead of `Hash`, which the reader ignores as ambiguous, so a parse, write,
  parse round trip no longer loses stereocentres. A wavy (unknown) double bond
  also stays unspecified through a round trip.

- The SMILES parser rejects an empty branch, `C()` or `C(=)C`, with
  `SmilesError::UnexpectedCharacter`, as OpenSMILES and RDKit do. It used to
  drop the branch, and with it any bond written inside it.

- The CDXML reader (`parse_cdxml`, `parse_cdxml_all` and their variants) sets
  E/Z bond directions from the drawing, so double-bond geometry reaches the
  SMILES and MOL writers, as it already did through `parse_chemdraw_block`.

- The CDXML reader finds atoms and bonds whose element name is followed by a
  line break (`<n` then `id="..."` on the next line), as ChemDraw writes them;
  such files used to parse as an empty molecule without an error.

- `chematic_iupac::name` no longer returns wrong names for structures outside
  its scope; it returns `NotSupported` instead. Affected: fused and cage ring
  systems and unsaturated non-aromatic rings (decalin was "cyclodecane"),
  enols and other unsaturated heteroatom compounds (`OC=C` was "ethanol"),
  branched groups on amines, thiols, haloalkanes, ethers and sulfides
  (`CCOC(C)C` was "1-ethoxypropane"), isopropyl and tert-butyl branches
  (`CCCC(C(C)C)CCC` was "4-propylheptane"), N-substituted amides
  (`CC(=O)NC` was "ethanamide"), phenols and anilines with two further
  substituents ("1-hydroxy-2,4-dimethylbenzene"), and chains longer than
  20 carbons.

- `chematic_iupac::name` numbers branched alcohols from the hydroxyl end
  (`CC(C)CC(C)O` is 4-methylpentan-2-ol, not "2-methyl-pentan-2-ol") and
  writes substituent prefixes without a hyphen before the parent
  ("2-methylpropan-2-ol"). Tertiary amines list N-substituents alphabetically
  ("N-ethyl-N-methylpropanamine"), symmetric sulfides use "di"
  ("dimethyl sulfide"), and haloalkane locants use the first point of
  difference ("1,2,5-trichloropentane"). Four or more identical groups use
  tetra/penta/hexa ("2,2,3,3-tetramethylbutane", was "2,2,3,3-?methyl..."),
  stems past C10 are spelled ("undecanoic acid", was "longanoic acid"), and
  identical hydroxy or amino groups on benzene take a multiplied suffix
  ("benzene-1,4-diol", was "4-hydroxyphenol"). Trisubstituted benzene names
  break locant ties alphabetically, so they no longer vary between runs
  ("1-chloro-3,5-dimethylbenzene").

- The SMILES parser rejects a ring closure that bonds an atom to itself
  (`C11`, `n11n11`, `C%11%11`) instead of building a self-loop bond, matching
  RDKit. The error is `SmilesError::InvalidBracketAtom` with the detail
  `ring closure N bonds atom A to itself`.

## [1.2.5] - 2026-11-26

### Fixed

- Reaction SVGs position components by their bounding boxes, with consistent
  spacing and theme-aware arrows and plus signs (#1294).
- Neutral three-coordinate boron uses trigonal-planar geometry in rule-based
  placement, ETKDG constraints and the legacy minimizer (#1296).
- Selected main-group centers with five or six electron domains use VSEPR
  placement and suitable angle handling, including ring cases (#1297).

## [1.2.4] - 2026-11-23

### Added

- Added opt-in checked Python conformer ensembles, including a mixed
  compatibility/corrected torsion-gradient profile, declared-stereo checks
  and bounded near-linear nitrogen repair. See the
  [checked ensemble guide](docs/reference/checked-conformer-ensembles.md).

### Fixed

- Corrected aromatic substituent placement, ETKDG ring-bond handling and
  DREIDING X–H bond parameters for either atom order (#1287).
- Corrected hybridization of two-coordinate cationic hydrogen for UFF
  bridging-hydrogen cases (#1282).
- Isolated generation and scoring errors by engine in the timed conformer
  evaluator. Previously unscored outputs require new measurements (#1282).

### Validation

- Recorded Linux and macOS source-wheel development and holdout evaluations
  for conformer recovery and common-coordinate force-field comparisons.
  The [evaluation index](benchmarks/README.md) links each protocol and
  its limitations. These measurements are tied to their recorded candidate
  wheels and hosts.


## [1.2.3] - 2026-11-22

### Compatibility

- Rust `cleanup(&Molecule)` retains its best-effort return type. The new
  `cleanup_checked` reports metal transformation errors. Python and WASM
  use the checked path. See [Cleanup migration](docs/reference/cleanup-migration.md).

### Fixed

- Cleanup preserves metal and ligand hydrogen counts in supported cases, retains selected aromatic copper coordination across input spellings, and preserves explicit zero hydrogen on a disconnected imine. It reports unresolved metal hydrogen changes, unstable detached metals and unsupported five-ligand tetrahedral centers.
- Bonded atom labels render charge, hydrogen count and isotope consistently in the shared SVG depiction path (#1281). EPS renders formal charges on atom labels (#1283).
- Corrected diagnostic format strings and widened traversal arithmetic in the bundled native InChI backend (#1273–#1277, #1279).

### Release checks

- Accept either order of compatible manylinux wheel tags and run the published Python 3.9 chemistry gate on Ubuntu 24.04.
- Keep the [v1.2.2 artifact verification](validation/results/release-channel-verification-v1.2.2.json) and [published comparison](benchmarks/2026-11-21-v122-published-comparison.md) as the baseline for release review.

## [1.2.2] - 2026-11-21

### Added

- Added bounded, editable readers and writers for DL-POLY HISTORY and CONFIG/REVCON, NWChem GEOMETRY, Tinker XYZ, Molden geometry/vibrations, and nonperiodic BIOGRF 200 across documented Rust, Python, WASM/Node and CLI surfaces. Unsupported variants and lossy edits return explicit errors.
- Extended opt-in RDKit-compatible fingerprints for Morgan, atom-pair, torsion, path, Layered and MACCS/count-simulation workflows.
- Added a bond-first MCS objective and bounded SMARTS output for observed atom/bond alternatives.

### Fixed

- Strengthened CIP and stereo handling for isotope priorities, auxiliary rules, lone-pair centers, cumulenes and allene ligand order. Unresolved configurations continue to abstain.
- Improved focused aromatic MCS search while retaining complete-ring, multi-input stereo and resource-limit checks.
- Kept RDKit-compatible Cleanup's transformed writer contract through Python and pickle; corrected bounded acid/base, charge, aromaticity and explicit-haptic-iron cases.
- Preserved typed source data in XYZ/ExtXYZ, V2000 MOL/SDF, CML, MolJSON and checked PDBQT conversion. Invalid or lossy values are refused or reported explicitly.

### Validation

- Moved Rust, Python/stub, WASM declaration and shared JSON compatibility checks to the v1.2.1 baseline.
- A pre-publication macOS arm64 wheel gate with RDKit 2026.03.6 recorded one CIP difference in the exposed 10,000 corpus: a native-parsed bridgehead amine is R where RDKit reports S; the RDKit-parsed chematic model reports S. Published-wheel gates retain this in the denominator.
- The v1.2.2 source Cleanup gate against RDKit 2026.09.1 matches 4,022/4,069 comparable stress rows and 9,996/10,000 broad rows. Relative to the 2026-10-24 source record, 47 and 2 previously exact rows differ. The record names every row and keeps the older result separate. Reionize matches 4,072/4,072 stress rows. These are fixed-corpus string comparisons, not chemical truth or published-wheel results.
- Earlier frozen holdout evidence remains historical: SDF graph/properties/stereo matched on 64/64 rows; broad MCS and exact 3D coordinate parity remained incomplete. It does not validate all v1.2.2 changes.

## [1.2.1] - 2026-10-23

### Documentation

- Consolidated the active roadmap, open-work ledger, compatibility and error
  contracts; shortened entry documents, the cookbooks, RDKit migration table,
  language-binding guide, MCP reference and GJF integrity contract; repaired
  moved links; retained referenced benchmark evidence and retired 88
  unreferenced intermediate records to the immutable `v1.0.41` history.

### Fixed

- SDF named properties now accept registry information before the field name
  and retain header-shaped lines inside values. Only an empty line ends a data
  item; headers without that separator are no longer guessed as new fields.
- Checked CML → CML conversion now retains the exact XML source, including
  both coordinate sets, properties and unknown extensions, with an explicit
  opaque-semantics report shared by Rust, CLI, Python and WASM.
- CML 2D coordinate output now retains supplied finite binary64 values instead
  of rounding to four decimal places, preserving positions through a rewrite.
- CML readers now decode decimal/hex XML character references and reject
  malformed charge/isotope/2D-coordinate values, conflicting isotope aliases
  and duplicate decoded atom IDs instead of silently changing the graph.
  Shared XML attribute decoding also avoids double-decoding literal entity
  spellings in CDXML/MRV attributes.
- Checked CJSON conversion now preserves standard root molecule names as well
  as the legacy `properties.name` alias. Conflicting names remain in exact
  source records but refuse MOL2 conversion instead of selecting a title.
  MOL2 → CJSON emits and verifies both matching name fields.

- Checked CJSON → MOL2 now retains signed formal charges in explicit UNITY
  attributes, independently of partial charges. Candidate charge verification
  requires exact graph correspondence. UNITY precedes BOND for Open Babel
  3.2.1 readback; isotope/stereo limitations and strict refusal remain explicit.
- Accurate CIP assignment now reports `oracle_unstable` when replacing a
  wildcard with carbon or fluorine reverses a distant tetrahedral R/S label,
  rather than returning a confident label for an unspecified atom.
- Fingerprint similarity search now applies inclusive Tanimoto thresholds
  exactly; a candidate just below the requested threshold is excluded.
- Cleanup no longer adds a spurious positive charge to a metal when a
  disconnected bracket carbon radical remains neutral, including mixed
  organozinc compounds.
- MCS now constructs a common non-induced subgraph, so extra closure bonds in
  one input no longer make the maximum depend on input order (`C1CC1` versus
  `CCC` now returns three atoms and two bonds in either order). Python
  `find_mcs_checked` raises a typed `mcs_resource_limit` error when a search
  limit is reached instead of returning `was_timed_out=False`; WASM reports the
  distinct `wasResourceLimited` state.

## [1.2.0] - 2026-10-21

### Added

- Python `read_xbs` / `XbsScene` read bounded static gray-style XBS scenes,
  retaining exact source, original record order and physical line numbers in
  immutable data. Unsupported commands and unresolved references are errors;
  drawing rules are retained without chemical bond inference.
- Rust `check_geometry` and Python `Mol.check_geometry` inspect supplied 3D
  coordinates without mutation, reporting bond-length outliers, nonbonded
  clashes, skipped references and declared-stereo outcomes independently.
- Typed `rdkit_compat.PatternFingerprint` facade for the native Pattern
  calculator, with exact folding to power-of-two widths through 2048 and checked
  structural mask/list/NumPy counter inputs. Counter and mask arguments remain
  compatibility no-ops, matching the pinned RDKit implementation.

- Checked Python TURBOMOLE ⇄ POSCAR geometry conversion retains 3D lattice
  vectors, unwrapped positions and fully fixed atoms, with source text and an
  explicit atom correspondence map. Unsupported partial constraints and restart
  data are rejected instead of silently discarded.

### Changed

- Route macOS symbol stripping through Apple's linker so source-built Python
  extensions remain loadable under macOS 27's stricter Mach-O `LINKEDIT`
  alignment checks.
- Update the MCP HTTP client's certificate-path validator and bundled root
  store to the releases that remove the distrusted emSign chain.
- Split oversized chemistry, reaction-stereo, standardization, CLI, CJSON,
  depiction, cache-state and evidence helpers into focused modules. The
  refactor is intended to preserve the public 1.x API and is guarded by the
  Rust, Python and WebAssembly compatibility lanes.
- Native RDKit-compatible cleanup uses sparse inline candidate indices and
  borrowed adjacency, preserving correction order and internal molecule state
  while avoiding a molecule-sized flag allocation and redundant scan.
- Python SMILES parsing no longer computes descriptor-model, aromatic-view or
  ring caches eagerly. The first consumer populates the same invalidated
  caches. On the fixed 1,000-row macOS source lane this reduces parse time
  from 5.715 ms to 3.185 ms and improves parse-plus-operation lanes while
  moving preparation cost into first use; prepared reuse is essentially
  unchanged. See the [dated record](benchmarks/2026-10-19-python-lazy-preparation.md).

### Fixed

- `rdkit_smiles_checked` now performs the bounded atom-order checks documented
  for v1.1.9 in addition to its existing one-step fixed-point check. Failures
  expose the first differing atom order and a typed reason. The bound is
  configurable from 2 through 256 and defaults to 32.
- Previous-release compatibility jobs now compare all changed publishable Rust
  crates, Python declarations/dependencies and generated WebAssembly TypeScript
  declarations against v1.1.9. Rust semver checks use the 1.2.0 minor-release
  policy while still rejecting breaking public API changes.
- RDKit-compatible Cleanup now handles three bounded metal representations
  and seven existing-anion acid/base transfers. Exact agreement on the pinned
  stress corpus rises from 3,923 to 3,933/4,069 with zero regressions. Generic
  Reionize remains separate because applying it unconditionally regresses
  neutral Cleanup rows. See the
  [dated record](benchmarks/2026-10-19-rdkit-cleanup-acid-metal-followup.md).
- Added a one-shot scorer and immutable row-level result for the frozen MCS,
  SDF-attribute and stereo/3D holdouts. The score keeps success, mismatch,
  refusal, invalid input and internal error separate and is retained as
  historical evidence rather than tuning data.
