# Isomer identity and conversion preservation against tool-independent truth: pre-registered scoring specification (2026-12-10)

Status: **registered, week 1 of the plan.** Written and committed before any
truth data are fetched, before any referee code exists, and before any tool
has been run on the sets below. Later edits are allowed only as dated
amendments at the end of this file; an amendment made after a set has been
scored cannot change how that set is scored.

## Question

On small molecules, does each toolkit

1. treat the same molecule as the same (atom order, spelling and file format
   must not change its identity),
2. tell different isomers apart (enantiomers, diastereomers, E/Z isomers,
   isotopologues, "unspecified" vs "specified"), and
3. keep the structure when converting between formats (no stereo flip, no
   stereo loss, no stereo invented where the source left it unspecified, no
   change of constitution, charge or isotope)?

The answer is graded against truth that **no compared toolkit produces**:
the experimental/ideal 3D geometry and connectivity deposited in the wwPDB
Chemical Component Dictionary (real-data set), construction rules (variants),
and published standards or literature (hard cases). RDKit agreement is not
truth.

## Compared versions (fixed)

| Tool | Version | Distribution | Binding |
|---|---|---|---|
| chematic | candidate frozen in week 6 (pilot: 1.3.4 and `main`) | PyPI wheel | Python |
| RDKit | 2026.9.3 | PyPI `rdkit` | Python |
| Open Babel | 3.2.1 | PyPI `openbabel` | Python (`openbabel.pybel`) |
| CDK | 2.14.1 | `cdk-2.14.1.jar` from the CDK GitHub release, SHA-256 `9b7b9b6b64b7cb0aeb9475ac3584a7ce4226fd922a9ebe8ba3da7b7653af2985` | JPype |
| OpenEye OEChem, ChemAxon | added only if a licence is provided before week 6; otherwise not reported | — | — |

Runner: GitHub-hosted `ubuntu-24.04`, x86-64, Python 3.12. A claim about the
WASM or Rust distributions requires repeating the final run with the
published npm package or crate respectively; the PyPI result does not carry
over.

Each tool is driven by one adapter file (`scripts/validation/isomer_truth/adapters/<tool>.py`)
using that tool's default settings and the documented call for each step
(for example 2D layout before writing a drawing from SMILES:
RDKit `Compute2DCoords`, Open Babel `gen2D`, CDK `StructureDiagramGenerator`,
chematic default writer). No per-molecule options, retries or fallbacks.
Adapter files are frozen by SHA-256 together with the chematic candidate;
a change after freezing voids the run.

## Truth

### Referee

Truth and grading come from a **referee**: a pure-Python implementation
(standard library + `networkx` only; it imports no cheminformatics toolkit)
that

- reads and writes plain isomeric SMILES (OpenSMILES), MDL V2000 and V3000
  (3D coordinates, 2D wedges/hashes, "either" bonds, `M  ISO`, `M  CHG`,
  `MASS=`, `CHG=`, `CFG=`), CDXML, and CDX (read; CDX write only to create
  inputs);
- represents a molecule as a labelled graph (element, formal charge, isotope,
  explicit H count, bond order) plus stereo elements: tetrahedral
  (incl. N+, P, S, Se, Si and isotope-induced centres), double-bond E/Z
  (incl. rings of 8 or more), allene and atropisomer axes; each element is
  *specified* with a parity relative to its neighbour order, or *unspecified*;
- decides identity by graph isomorphism that must also map every stereo
  parity consistently (so meso forms and stereo made equivalent by symmetry
  come out "same" without any perception rule);
- defines an element as stereogenic when inverting it alone gives a
  molecule that is not identical by the rule above.

No aromaticity model, valence model or CIP rule is used for grading.
Bond orders are compared after Kekulé/aromatic normalisation by the referee's
own matching (an aromatic output must admit a Kekulé assignment equal to
the truth's up to automorphism).

Referee validation before any scoring (results committed with the referee):
unit cases written by hand for every stereo element type; the 300 molecules
of the CIP validation suite (Hanson et al. 2018) checked for identity of each
molecule with itself under 10 random atom orders and with each single
inversion; every case where the referee disagrees with **all** four tools is
sent to human adjudication (below) and the referee is fixed or the case is
excluded with its reason, before the final run.

### Real-data set (target ~3,000 molecules)

- Source: wwPDB CCD mmCIF (`components.cif`) entries, NON-POLYMER, first
  released **2019-01-01 to 2020-12-31**. Every PDB window used by earlier
  chematic holdouts (2021-01 onward) is excluded by construction.
- Truth structure: CCD bonds (`chem_comp_bond`, value_order, aromatic flag),
  formal charges, and the **ideal coordinates** for stereo parity. A
  component is excluded (reason recorded) if its ideal and model coordinates
  disagree on any stereo parity, if a stereogenic element is planar within
  0.05 Å (signed-volume tolerance), if ideal coordinates are missing, or if
  CCD `pdbx_stereo_config` (R/S/E/Z flags) contradicts the geometry on
  stereogenicity (flags are used only as this consistency check, not as
  labels).
- Filters: organic elements (H, B, C, N, O, F, Si, P, S, Cl, Se, Br, I),
  one fragment, 6-100 heavy atoms, at least 50 % of components keep a
  stereogenic element (stratified sampling to this share; the rest are
  stereo-free controls for false assignment).
- Overlap screen against all development data (rdkit-js 10k, ChEMBL and
  stress corpora, every committed holdout manifest, CIP corpora under
  `validation/`): drop a component whose InChIKey connectivity block or
  generic Bemis-Murcko scaffold appears in any of them. The screen uses
  RDKit only to compute keys; the counts removed are reported.
- Order: sha256 of the component id; take the first 3,000 survivors.
  The final N is confirmed after the pilot (below) and before the final run.

### Hard cases (target ~300)

Categories, each with a minimum of 15 cases: bridgehead C and N (incl.
Tröger's base), atropisomer axes (biaryl, amide), allenes and cumulenes,
unspecified E/Z next to specified ones, E/Z in rings of 8-12 atoms,
pseudo-asymmetric centres (r/s), meso and C2-symmetric diastereomers,
isotope-induced stereocentres (D, 13C), heteroatom centres (sulfoxide,
sulfonium, phosphine oxide, phosphonium, ammonium, silicon), stereo next to
charge-separated groups, enhanced stereo groups (V3000 only), and molecules
where the same constitution appears with two or more stereo spellings.
Truth for each case is recorded with its basis (standard, literature DOI or
construction rule). Cases come from the literature and construction, not
from tool output and not from chematic development failures; their source
list is fixed before any tool runs on them.

### Development and pilot data

Pilot: CCD components first released 2018-01-01 to 2018-12-31, same
filters, 500 molecules. The pilot is used to debug the harness and to fix N
and may be inspected; it is not part of any reported result. chematic fixes
found in weeks 3-6 may use development and pilot data only.

## Tasks and paths

Every input is generated by the referee from truth (never by a compared
tool). Each molecule is presented in **two atom orders**: the CCD order and
one sha256-seeded random permutation. Drawings (2D MOL, CDXML, CDX) are made
by projecting the ideal coordinates onto the plane of best fit and writing
wedges from out-of-plane displacement (IUPAC 2006 conventions); the
referee must read its own drawing back to the truth, otherwise the next
projection axis is tried and the molecule is excluded for that format
after three failures (reason recorded).

### T1 Identity

For each molecule M, the referee builds variants: (a) same molecule, new
atom order and new SMILES spelling; (b) enantiomer (all specified elements
inverted); (c) one-element epimer per stereogenic element (up to 3);
(d) one E/Z flip per stereogenic double bond (up to 3); (e) one element
made unspecified (up to 3); (f) one isotope change (13C on a referee-chosen
atom). The truth label same/different comes from the referee identity rule
(a meso enantiomer is "same").

The tool decides "same" when its canonical isomeric SMILES strings are
equal (primary; RDKit `MolToSmiles`, Open Babel `can`, CDK
`SmiFlavor.Absolute`, chematic canonical isomeric SMILES). Standard InChI
equality is reported as a secondary lane. Inputs: SMILES and 3D V2000.

### T2 Conversion

Grading: the referee reads the output and compares it with the truth.
Paths (source -> target):

| Path | chematic | RDKit | Open Babel | CDK |
|---|---|---|---|---|
| SMILES -> SMILES (canonical) | ✓ | ✓ | ✓ | ✓ |
| SMILES -> V2000 (2D) | ✓ | ✓ | ✓ | ✓ |
| SMILES -> V3000 (2D) | ✓ | ✓ | ✓ | ✓ |
| V2000 2D -> SMILES | ✓ | ✓ | ✓ | ✓ |
| V2000 3D -> SMILES | ✓ | ✓ | ✓ | ✓ |
| V3000 2D -> SMILES | ✓ | ✓ | ✓ | ✓ |
| V2000 2D -> V3000 | ✓ | ✓ | ✓ | ✓ |
| V3000 2D -> V2000 | ✓ | ✓ | ✓ | ✓ |
| SDF (multi-record V2000) -> SMILES | ✓ | ✓ | ✓ | ✓ |
| CDXML -> SMILES | ✓ | ✓ | ✓ | — |
| CDXML -> V2000 | ✓ | ✓ | ✓ | — |
| V2000 2D -> CDXML | ✓ | ✓ | ✓ | — |
| SMILES -> CDXML | ✓ | ✓ | ✓ | — |
| CDX -> SMILES | ✓ | ✓ (`HasChemDrawCDXSupport`) | ✓ | — |
| CDX -> V2000 | ✓ | ✓ | ✓ | — |

Capability was checked on 2026-12-10 with the versions above: CDK 2.14.1
has no ChemDraw reader or writer; Open Babel and RDKit read CDX but do not
write it; Open Babel writes V3000 with output option `3`. CDX output is not
scored (only chematic writes it). A tool's comparison with chematic uses
only the paths both support ("pairwise common scope"); coverage is reported
next to accuracy.

Secondary (reported, not in the primary metric): **cross-reader matrix**,
where each tool's output is also read by every other tool and graded by the
referee, to find files that only their writer reads correctly.

### What each format must preserve

| Information | SMILES | V2000 | V3000 | CDXML / CDX |
|---|---|---|---|---|
| Constitution, charges, isotopes, explicit H | must | must | must | must |
| Tetrahedral centres (incl. heteroatom, isotope-induced) | must | must | must | must |
| Double-bond E/Z incl. rings >= 8 | must | must | must | must |
| E/Z explicitly unspecified | absence | "either" bond (stereo 3) or crossed | `CFG=2` | either/crossed |
| Allene axis | must (`@` on centre) | must | must | must |
| Atropisomer axis | not expressible | must (wedges) | must | must |
| Enhanced stereo groups (AND/OR/ABS) | not expressible | not expressible | must | not expressible |

"Not expressible" items are removed from the accuracy denominator for that
path and reported in a separate **diagnostic rate**: the share of such items
where the tool signals the loss in a machine-readable way (exception,
error return or structured diagnostic). Log text alone is counted as
"logged" and shown separately. chematic must return a typed reason for
every not-expressible item (a target of this plan, not a condition for
others).

### Outcome classes (per item)

`correct`, `stereo_flip` (a specified element inverted),
`stereo_loss` (a specified stereogenic element unspecified or missing),
`false_assignment` (an element unspecified in truth comes out specified,
including non-stereogenic wedges turned into configurations),
`constitution_change` (graph, charge, isotope or H count differs),
`refused_typed`, `failed` (exception or unreadable output),
`timeout` (60 s per item). Only `correct` counts as correct. **Silent**
errors are the first four classes without any error signal from the tool.

## Metrics

- **Primary**: item accuracy over every pre-declared item (molecule x atom
  order x task/path) in the pairwise common scope on the real-data set.
  Refusals of valid input, failures and timeouts count as wrong; answer rate
  (`1 - refused - failed - timeout`) is shown next to it, together with
  per-path and per-format results.
- **Safety (hard cases)**: count of silent `stereo_flip`, `stereo_loss` and
  `false_assignment` items.
- **Comparison**: paired difference chematic minus tool on the same items,
  95 % confidence interval by cluster bootstrap over molecules (10,000
  resamples, seed 20261210, percentile interval).

### Targets and claim rule (fixed now)

- First pass for chematic: primary accuracy >= 99.5 % and zero silent flips,
  losses and false assignments on hard cases.
- The words "highest accuracy" may be used only when, for **every** compared
  tool, the lower bound of the 95 % interval of the paired difference is
  above zero, **and** a person outside the project has re-run the final
  scoring with the published commands and obtained the same per-item
  results. The claim must name the scope (small molecules, isomer identity
  and conversion, the paths above) and the compared products and versions.

## Human steps (cannot be done by the maintainers' tools)

1. **Blind adjudication**: hard-case truth, and every item where the
   referee disagrees with all tools, is reviewed by a person outside the
   project with tool names removed (outputs relabelled A-D). Their
   decision is final and recorded with their name or an anonymous id.
2. **External re-run** of the final scoring (above).
Until both are done, results are reported as "self-scored".

## Final run (weeks 6-8)

Freeze the chematic candidate (tag + PyPI wheel), adapters and referee by
hash; fetch the real-data and hard-case sets in the workflow; run once;
publish per-item outcomes, exclusion reasons and the reproduction command.
If chematic is changed after the final run, the next score requires a new
unused set (CCD 2017 window, then earlier).

## Out of scope for this round

Reactions, polymers/S-groups, coordination and organometallic stereo
(square planar, octahedral), tautomer identity, CIP label strings (CIP
labels are a regression lane on the CIP validation suite, not a scored
metric here), MCS, search, standardisation, 3D generation (later rounds).

## Amendment 1 (2026-12-10, before any truth data were fetched)

Made while writing the referee (`scripts/validation/isomer_truth/referee/`),
before any CCD data or tool output on the sets above existed in this
project's working copies.

1. **Stereo eligibility for truth built from 3D** (CCD ideal coordinates):
   any atom with four neighbours (explicit H counted); three-coordinate S,
   Se, Te, P, As; three-coordinate neutral N only in a 3-membered ring or
   as a bridgehead (a non-adjacent atom reachable by three vertex-disjoint
   paths); double bonds between C/N/Si not in a ring smaller than 8, not
   cumulated, with a substituent on both ends. A neighbour vector set with
   |det| < 0.05 or an E/Z dihedral with |cos| < 0.17 is "ambiguous
   geometry" and excludes the component. Eligible but non-stereogenic
   elements are dropped by the identity rule.
2. **Release window** is read from `_chem_comp.pdbx_initial_date` in
   `components.cif` (offline, reproducible), status `REL`; components named
   in any earlier holdout manifest are removed as well.
3. **CCD flag check is one-directional**: a component is excluded only when
   CCD marks an atom R/S that the referee does not find stereogenic.
   Stereogenic units that are not CIP centres (ring cis/trans,
   pseudo-asymmetric pairs) are kept even though CCD flags them `N`.
4. **SMILES whose first atom is a three-coordinate stereocentre**
   (for example `[S@](=O)(C)c1ccccc1`): OpenSMILES does not say where the
   lone pair goes when the centre starts the string, and toolkits differ
   (checked 2026-12-10: RDKit 2026.9.3 and chematic 1.3.4 read and write it
   one way, Open Babel 3.2.1 and CDK 2.14.1 the other). The referee reads
   it with the lone pair first (as OpenSMILES specifies for an implicit
   hydrogen) and flags the item `lone_pair_first`. Such items are reported
   separately and sent to blind adjudication; they are not counted in the
   primary metric until the adjudication rule is fixed (before the final
   run). Referee-generated inputs never start at such a centre.
5. **Truth data are fetched only inside the GitHub workflow** (the cloud
   development container cannot reach wwPDB/RCSB), so the people fixing
   chematic do not see the scored components before the final run. The
   pilot set (2018) is fetched the same way and may be inspected.

## Amendment 2 (2026-12-10, after the pilot only; no scored set fetched)

Referee changes found with the 2018 pilot (inspectable by design):

1. Aromatic SMILES atoms with an exocyclic double bond (`O=c1cccc[nH]1`)
   were not kekulized; fixed (it had made 100+ RDKit/Open Babel SMILES
   outputs unreadable).
2. A wedge or hash whose narrow end is an atom that cannot be a
   tetrahedral centre (for example an sp2 carbon) carries no meaning
   (IUPAC 2006 ST-1) and is ignored; the same eligibility rule as for 3D
   now applies to drawings (an atom with three single-bonded neighbours
   and one implicit H is eligible).
3. **Ambiguous drawings.** A wedged centre whose drawing has an unsigned
   volume below 0.05 (unit bond vectors, wedge z = ±1; typically a
   T-shaped centre with two plain bonds at 180°) is read as unspecified
   and the item is reported as `ambiguous_drawing`, which is not correct.
   Pilot evidence: 2D molfiles written by RDKit 2026.9.3 and chematic 1.3.4
   for bridged bicyclic amines (pilot components JOG, JO7, DV5) are read
   back correctly by RDKit and chematic but as the other enantiomer by Open
   Babel 3.2.1 and CDK 2.14.1.
4. **Cages.** When inverting all bridgehead specifications of one ring
   system together gives the same molecule (1-substituted adamantane), they
   carry no stereo information and are dropped before comparison.

## Amendment 3 (2026-12-10, after pilot run 3 only; no scored set fetched)

Referee changes found with the 2018 pilot:

1. **Conjugated E/Z in the referee's SMILES writer.** Single bonds between
   two stereo double bonds now carry one mark that satisfies both, and every
   marked bond next to a double bond is constrained. Before, inputs written
   for conjugated dienes (HVS, 9B0, JRA) could encode a different isomer
   from the truth.
2. **Ring double bonds in SMILES.** `/` `\` marks around a double bond in a
   ring smaller than 8 declare nothing (same rule as the geometry and
   drawing readers); the SMILES reader now ignores them. Conjugated marks
   reach such bonds (JRA, a pyrrole-derived pigment).
3. **Mobile-H chalcogen centres.** A P, As, S or Se centre with a terminal
   `=X` and a terminal `-XH` or `-X(-)` (X = O, S, Se, Te) is not
   stereogenic: moving the H or the charge exchanges the two ligands (as in
   InChI's mobile-H layer). Its specification is dropped before comparison
   (FK4 `O[P@@H](OR)=O`; all four tools lost it).

## Amendment 4 (2026-12-10, decided by the maintainers; no scored set fetched)

1. **Comparators.** No OEChem or ChemAxon licence is available, so the
   comparison is RDKit, Open Babel and CDK only.
2. **Hard-case truth without a third-party adjudicator.** No blind
   adjudicator is available. A hard case enters the scored set only when its
   configuration is fixed by a cited source (crystal structure, CCD/PDB
   entry, or a primary paper naming the isomer); cases the source leaves
   ambiguous are listed as excluded with the reason.
3. **Claim rule unchanged.** No external re-run is available, so results
   are published with per-case outcomes, confidence intervals and
   reproduction commands, but no "highest accuracy" (or equivalent) claim is
   made. The claim becomes possible only if an independent party later
   re-runs the frozen candidate and reproduces the result.

## Amendment 5 (2026-12-16, before any hard-case result was scored)

1. **Hard-case source.** The CIP Validation Suite v1.0 (Hanson, Mayfield,
   Vainio, Yerin, Musacchio, Redkin, J. Chem. Inf. Model. 2018, 58,
   doi:10.1021/acs.jcim.8b00324): 300 structures, each given as SMILES, a 2D
   molfile and a 3D molfile. Files are fetched in the workflow and checked
   against pinned SHA-256s (`referee/cipvs.py`). Truth = the 3D file; an entry
   enters only when the three encodings are the same molecule (276 of 300;
   the authors' agreement stands in for an adjudicator, amendment 4). Axial,
   helical and cumulene units (24) are outside the referee's model and are
   excluded with that reason. Workflow: `isomer-truth-hard.yml`.
2. **Hard-case drawings.** When none of the three projections of the 3D
   truth gives a drawing the referee reads back as the truth (23 crowded
   cages and polycycles), the suite's own 2D molfile is the MOL input for the
   original atom order; V3000/CDXML inputs are not made for those entries.
3. **chematic version.** The published wheel compared is now 1.3.7 (latest
   on PyPI on 2026-12-16; 1.3.4 was used for the pilot).
4. **Referee writer.** Two E/Z marks on one double-bond end are now
   constrained to the same normalized value (they were constrained to
   opposite values, which made some trisubstituted conjugated alkenes
   unwritable, VS049).
5. **Referee reader: E/Z needs a trigonal end.** In a 2D drawing (MOL,
   CDXML, CDX), a double bond whose end has its two substituents drawn on
   the same side of the bond axis (or one on the axis) has no defined E/Z:
   the reader takes no configuration from it and flags `ambiguous_ez`, which
   turns a resulting loss into `ambiguous_drawing`, as `ambiguous_wedge`
   does for wedges. Before, the reader took the first substituent as the
   reference, so the outcome of such a drawing depended on atom order (found
   on VS293, where a fused 10-membered ring is drawn with both ring bonds of
   a fusion atom on one side). Applies to every tool.

## Amendment 6 (2026-12-16, before any CCD hard-category component was fetched)

1. **CCD hard categories.** To cover categories the CIP Validation Suite
   lacks, hard cases also come from CCD components first released
   2010-01-01 to 2017-12-31 (same filters as the real set; this window is
   then consumed). `referee/categories.py` puts each component with stereo
   into the first category it matches, in this order: `bridgehead_n`
   (nitrogen stereocentre), `hetero_centre` (S, P, Si, Se, As, Ge, Sn, B or
   N+ centre), `isotope_centre`, `medium_ring_ez` (E/Z in a ring of 8-12),
   `bridgehead_c` (two or more bridgeheads of one bridged system),
   `charged_neighbour` (stereo unit on or next to a charged atom),
   `conjugated_ez`, `many_centres` (six or more stereo units). Each
   category takes its first 15 components by SHA-256 of the component id;
   a category with fewer is reported with its count. Truth is the CCD ideal
   geometry, as for the real set (the CCD entry is the cited source,
   amendment 4).
2. **Not covered.** Atropisomer axes, allenes and enhanced stereo groups
   remain outside the referee's model and are not scored.
3. **Reporting.** Results are reported per category next to the CIP
   Validation Suite results; the safety metric counts both sets.
