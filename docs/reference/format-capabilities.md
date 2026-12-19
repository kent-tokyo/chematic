# Format capability matrix

The [format-record CLI](format-record-cli.md) exposes bounded inspection and
rewriting for selected format-specific records; POS is inspect-only.


This page is the short map of chematic's format surfaces. A check mark means an
API exists; it does not mean that every feature of the external format is
supported or preserved. Use checked APIs and format-specific references when
coordinates, stereo, charges, properties, or opaque metadata matter.

See [language bindings](language-bindings.md) for API names,
[errors and limits](error-and-limits.md) for refusal behavior, and
[Open Babel file-I/O scope](openbabel-file-io.md) for comparison rules.

## Any-to-any conversion hub

[Any-to-any format conversion](format-conversion.md) converts between every
registered Open Babel format ID (`chematic convert`, `chematic.convert`,
`convert_formats`), perceiving bonds from coordinates where the source has none.

## Common format conversion bridge

Python `convert_format` accepts SMILES, MOL/SDF V2000, MOL V3000, MOL2, CML,
ChemicalJSON, MolJSON, CDXML, PDB, XYZ, PDBQT, and Gaussian input. The WASM
`convert_common_format` surface intentionally covers the topology-focused
subset: SMILES, MOL/V3000, MOL2, CML, ChemicalJSON, MolJSON, and CDXML.

The bridge is for bounded interoperability. It does not promise byte identity
or preservation of every format-specific field. PDB, XYZ, and PDBQT output
requires 3D coordinates. Multiple-record SDF work should use the SDF document
or iterator APIs instead of relying on implicit first-record selection.

Exact-source routes are available for validated same-format MOL2, CJSON, and
SDF documents. Cross-format conversion reconstructs the declared graph,
coordinate, and metadata subset and reports or refuses unsupported loss.

## Core support matrix

`R` and `W` mean read and write. `Bounded` means a documented subset. A dash
means the operation is not exposed on that binding.

| Format | Rust | Python | WASM / Node | Main boundary |
|---|---|---|---|---|
| SMILES | R/W | R/W | R/W | Graph/stereo text; not an identity key |
| SMARTS | match | validate/match | match | Query evaluation, not a general writer |
| [FASTA / one-letter sequence](fasta-sequences.md) | R/W | R/W | R/W | Peptide (L/D), RNA, DNA as all-atom `AnnotatedMolecule`; every record of a file; same graph and atom order as RDKit `MolFromSequence` |
| BGF / BIOGRF 200 | bounded R/W | bounded R/W | bounded R/W | [Editable nonperiodic atom/connectivity records](bgf-records.md); periodic/extended dialects refuse |
| VASP structure (`POSCAR`, `CONTCAR`, `VASP`) | bounded R/W | bounded R/W | — | [VASP 5 structure profile](crystal_scope.md); explicit species required |
| [POS crystal basis (`pos`)](pos-crystal.md) | bounded R | bounded R | bounded R | One basis table, optional primitive vectors and opaque source; units not inferred |
| [FPS fingerprints (`fps`)](fps-interchange.md) | bounded R/W | bounded R/W | bounded R/W | Streaming fingerprint records and header fields; no fingerprint-algorithm compatibility claim |
| Standard InChI (`inchi`) | bounded R / optional W | bounded R / optional W | — | Standard generation requires native-inchi; default pure-Rust output is InChI-like, not standard |
| Standard InChIKey (`inchikey`) | optional W | optional W | — | Standard generation requires native-inchi; default pure-Rust key is not standard |
| SVG depiction (`svg`) | W | W | W | Depiction, not structure-preserving exchange |
| PNG depiction (`png`) | optional W | — | — | Rust renderer requires png feature; not an editable structure |
| ChemDraw binary (`cdx`) | bounded R | bounded R | bounded R | Concrete-molecule projection; unsupported chemistry or unapproved metadata loss refuses |
| TURBOMOLE coordinates (`tmol`) | bounded R/W | bounded R/W | — | Standalone nonperiodic or 3D coordinate documents; explicit units and frozen flags |
| Ketcher KET (`ket`) | bounded R/W | — | — | Rust molecular graph and coordinate subset; rich KET and reactions are not covered by this row |
| Gaussian Z-matrix (`gzmat`) | bounded W | bounded W | — | Geometry template from caller-selected references; no deck parser |
| GAMESS input (`gamin`, `inp`) | bounded W | bounded W | — | Geometry template; calculation controls are not inferred |
| [GRO (`gro`)](gro-trajectory.md) | bounded R/W | bounded R/W | bounded R/W | Labeled frames; Python/WASM whole-file trajectory APIs |
| MDL RXN (`rxn`) | bounded R/W | bounded R/W | bounded R/W | V2000 document profile across bindings; Rust and Python additionally expose V3000 |
| Reaction SMILES (`rsmi`) | bounded R/W | bounded R/W | bounded R/W | Reaction graph representation; checked conversion limits apply |
| Ghemical (`gpr`) | bounded R/W | bounded R/W | bounded R/W | [Version 100, one nm coordinate set and optional partial charges](gpr-preservation.md); CLI also available |
| HIN | bounded R/source W | bounded R/source W | inspect/source W | No edited-graph writer |
| MOL/SDF V2000/V3000 | R/W | R/W | R/W | Use checked/source routes for stereo and SD fields |
| MOL2 | R/W | R/W | R/W | Typed/charge/metadata preservation is profile-specific |
| CML | R/W | R/W | R/W | Single-molecule checked profiles; unknown XML is not interpreted |
| ChemicalJSON | R/W | R/W | R/W | Strict local ChemicalJSON profile |
| MolJSON | R/W | R/W | R/W | [Local atom-record dialect and non-node H counts](moljson-hydrogens.md); differs from upstream oxpig schema |
| CDXML | bounded R/W | bounded R/W | bounded R/W | Rich editing and all ChemDraw semantics are out of scope |
| PDB | R/W | R/W | R/W | Model/record and metadata handling is API-specific |
| mmCIF | R/W | R/W | R/W | Molecular and crystallographic profiles are distinct |
| Free Form Fractional (`fract`) | bounded R/W | bounded R/W | bounded R/W | [Single-cell decimal/uncertainty record](fract-preservation.md); CLI also available |
| CIF, small molecule | R/W | R | — | No Python writer or WASM surface |
| PQR | R/W | R/W | R/W | Numeric atom fields are checked |
| UniChem XYZ (`unixyz`) | bounded R/W | bounded R/W | bounded R/W | [Single-record title, atomic numbers and exact coordinate decimals](unixyz-preservation.md); CLI also available |
| XYZ / Extended XYZ | R/W | R/bounded W | R/W | Plain XYZ has no bonds; Python typed ExtXYZ R/I/S/L columns; WASM writes R only |
| [Tinker XYZ (`txyz`)](tinker-xyz.md) | bounded R/W | bounded R/W | bounded R/W | Single typed frame with explicit connectivity and optional cell; no bond-order perception |
| [DL-POLY CONFIG/REVCON](dlpoly-config.md) | bounded R/W | bounded R/W | bounded R/W | Single record; source-unit positions/velocities/forces and cell; imcon 0..3 |
| [Molden geometry/vibrations](molden-vibrations.md) | bounded R/W | bounded R/W | bounded R/W | Explicit units and IR/Raman/modes; refuses GTO/MO and trajectories |
| PDBQT | R/W | R/W | R/W | Rigid checked-output profile |
| QCSchema | R/W | R/W | validate/read | No general WASM AtomicInput/Result writer |
| NWChem input (`nw`), Cartesian GEOMETRY block | bounded R/W | bounded R/W | bounded R/W | [Units, center tags and nuclear attributes](nwchem-geometry.md); full calculation decks refuse |
| ORCA input | R/W | R/W | R/W | Explicit units; checked xyz output retains represented fields and numeric bits |
| ORCA output | R | R | R | No writer |
| Gaussian input/log | R/W or R | R/W or R | bounded | Input and output are separate APIs |
| Gaussian Cube | R/W | R/W | R/W | Volumetric grid profile |
| [XCrySDen XSF / AXSF](xcrysden-xsf.md) | R/W | R/W | R/W | Periodicity, global and per-step cells, all frames with forces; INFO/DATAGRID blocks kept verbatim; no bonds |
| [Gaussian formatted checkpoint (`fchk`)](gaussian-fchk.md) | R/W | R/W | R/W | Every section kept, reals as source tokens, byte-identical round trip; geometry in Å; no bonds |
| [CSSR (`cssr`)](cssr.md) | R/W | R/W | R/W | Cell, space-group text, titles, fractional or Cartesian atoms with neighbor lists and charges; CCDC columns |
| [Alchemy (`alc`)](alchemy.md) | R/W | R/W | R/W | Typed atoms with charges and typed bonds; Open Babel columns, byte-identical rewrite |
| [Chem3D Cartesian (`c3d1`, `c3d2`)](chem3d.md) | R/W | R/W | R/W | Atoms with type numbers and neighbor lists; Open Babel columns, byte-identical rewrite; no bond orders |
| [Biosym / Materials Studio CAR (`car`)](biosym-car.md) | bounded R/W | bounded R/W | bounded R/W | Single frame; header, PBC cell, molecules of atoms with residue, potential type, element and charge; Materials Studio columns |
| [PubChem compound XML (`pc`)](pubchem-xml.md) | bounded R/W | bounded R/W | bounded R/W | Structure, charge, isotope and conformers; source-preserving coordinate edits, stereo/properties not applied |
| [PubChem compound JSON (`pcjson`)](pubchem-json.md) | bounded R/W | bounded R/W | bounded R/W | Numeric or named enum codes; existing conformer-coordinate edits retain source metadata; structural edits refuse |
| [SHELX `.ins` / `.res`](shelx-files.md) | R (source W) | R | R | Cell, LATT/SYMM/SFAC/FVAR, atoms with free-variable decoding, Q peaks apart; lines kept byte for byte; asymmetric unit, no bonds |
| [Quantum ESPRESSO pw.x output (`pwscf`)](pwscf-output.md) | R | R | R | Every configuration of every run with cell, energy, forces and stress; Å; no bonds; no writer |
| [CASTEP output (`.castep`)](castep-output.md) | R | R | R | Every run and ionic step with cell, energies, force tables, stress; Å; no bonds; no writer |
| [Jaguar output (`jout`)](jaguar-output.md) | R | R | R | Input, symmetrized, step and final geometries with SCF energies, LMP2, charge and multiplicity; no bonds; no writer |
| [Molpro output (`mpo`)](molpro-output.md) | R | R | R | `ATOMIC COORDINATES` and optimization geometries, every `!` energy line, charge and multiplicity; no bonds; no writer |
| [ADF output (`adfout`)](adf-output.md) | R | R | R | `ATOMS` table, optimization steps, step and bonding energies, charge and multiplicity; no bonds; no writer |
| [NWChem output (`nwo`)](nwchem-output.md) | R | R | R | Every geometry table with its SCF/DFT energy, total energies, gradient tables, charge and multiplicity; no bonds; no writer |
| [GAMESS / Firefly output (`gamout`)](gamess-output.md) | R | R | R | Input geometry, every optimization step with its SCF energy, charge and multiplicity; no bonds; no writer |
| [DALTON molecular input (`dalmol`)](dalton-input.md) | bounded R/W | bounded R/W | bounded R/W | NoSymmetry Cartesian groups; global or per-type basis, charge, Å or bohr retained |
| [Feature (`feat`)](feature-format.md) | bounded R/W | bounded R/W | bounded R/W | One XYZ-style frame with title and coordinates; no bond inference |
| [PCModel (`pcm`)](pcmodel.md) | bounded R/W | bounded R/W | bounded R/W | ATOMTYPES 1, type codes, XYZ, connection/orders and partial charges; no inferred elements |
| [MacroModel (`mmd`, `mmod`)](macromodel.md) | bounded R/W | bounded R/W | bounded R/W | 19-field atoms, type codes, connection/order slots, XYZ and partial charge; fixed-column exact output |
| [Cacao Cartesian (`caccrt`)](cacao-cartesian.md) | bounded R/W | bounded R/W | bounded R/W | `DIST 0 0 0`, title, six CELL values and XYZ; cell/coordinate semantics not inferred |
| [Ball and Stick (`bs`)](ball-stick.md) | bounded R/W | bounded R/W | bounded R/W | Title, elements, XYZ and neighbor lists; no bond order, atom charge or stereo |
| [Chemical Resource Kit (`crk2d`, `crk3d`)](crk.md) | bounded R/W | bounded R/W | bounded R/W | Single group, XYZ, group charge/spin, bond order/style; no inferred atom charge or stereo |
| [PQS Cartesian input (`pqs`)](pqs-input.md) | bounded R/W | bounded R/W | bounded R/W | Inline `TEXT` and `GEOM=PQS` Cartesian template in Å; other cards and external geometry refuse |
| [Q-Chem input (`qcin`)](qchem-input.md) | bounded R/W | bounded R/W | bounded R/W | Single Cartesian job with optional comment and REM lines; bohr or ambiguous unit settings refuse |
| [Open Babel ADF (`adf`)](adf-input.md) | bounded R/W | bounded R/W | bounded R/W | Open Babel Cartesian template with title, charge and spin; flat Basis/Geometry lines retained as opaque text |
| [Molpro input (`mp`)](molpro-input.md) | bounded W | bounded W | bounded W | Explicit angstrom XYZ geometry only; no electronic state or calculation settings |
| Jaguar input (`jin`) | bounded R/W | bounded R/W | bounded R/W | Optional title and element-plus-number atom labels, Cartesian `&zmat` and selected `&gen` keywords, checked charge and multiplicity |
| [MDFF (`POSFF`, `CONTFF`)](mdff.md) | bounded R/W | bounded R/W | bounded R/W | Cartesian/fractional cells; separate labeled API retains generic type labels and six extra numeric columns; optional IONS.POT |
| [CML Reaction (`cmlr`)](cml-reaction.md) | bounded R/W | bounded R/W | bounded R/W | Single-step molecular graph with positive integer reactant/product counts; cml, mechanism, reactionList or reaction root; geometry API retains complete 2D/3D coordinates, reaction id/title and named conditions with qualified units, type and dictionary reference; direct graph output supports a tested Indigo subset; fractional counts and other metadata refuse |
| [Q-Chem output (`qcout`)](qchem-output.md) | R | R | R | Every orientation frame with its SCF energy, charge and multiplicity; no bonds; no writer |
| OpenDX | R/W | R/W | R/W | Strict and explicitly lossy writers |
| ChemDoodle JSON | bounded R/W | bounded R/W | — | Molecular graph subset |
| DL-POLY HISTORY, Classic text | bounded R/W | bounded R/W | bounded R/W | [All-frame records in raw source units](dlpoly-history.md); modern/binary layouts refuse |
| LAMMPS data | R/W | R/W | R/W | Units and atom styles are explicit |
| LAMMPS dump/trajectory | R/W | R/W | R/W | Streaming/materialization differs by binding |
| GROMACS XTC, TRR; CHARMM/NAMD DCD | bounded R/W | bounded R/W | bounded R/W | New in 1.3.4. Rust streams frames with seekable indices; Python, WASM and CLI (`trajectory-convert`) read and write whole files via frame JSON. Å, Å/ps, kJ/(mol Å); XTC large-system magic and data a format cannot store refuse |
| MRC/CCP4 maps, DelPhi PHI, XSF/AXSF data grids | bounded R | bounded R | bounded R | New in 1.3.4. Volumetric grids for `chematic-surface` sampling and isosurfaces; explicit subsets per format |
| ViewMol (`vmol`) | bounded R/W | bounded R/W | bounded R/W | [Raw unit factor, fixed axes, title and explicit Angstrom projection](viewmol-preservation.md); CLI also available |
| DMol3, MOPAC, FHI-aims, EXYZ | R/W | R/W | — | Cartesian geometry profiles |
| [LPMD 2.0 L](lpmd-preservation.md) | bounded R/W | bounded R/W | bounded R/W | All frames, oriented cells, raw columns; explicit Cartesian projection |
| [GROMOS96](gromos96-preservation.md) | bounded R/W | bounded R/W | bounded R/W | All supported blocks/frames and labels; caller-owned units |

## Checked conversion reports (initial adapter)

`convert_with_report`-style APIs separate output from observations about dropped
or unsupported meaning. Inspect the report before accepting an output. Strict
paths refuse when the requested contract cannot be preserved; lossy paths must
be selected explicitly.

This contract is narrower than successful parsing. A parser may accept a file
while a requested cross-format conversion still refuses because the target
cannot carry required coordinates, charges, stereo, properties, or metadata.

## Immutable ChemicalJSON records

The local CJSON profile rejects duplicate keys, malformed known arrays,
self/duplicate bonds, unsupported order tokens, and conflicting molecule-name
declarations. Unknown fields can be retained as opaque source data, but they are
not treated as interpreted chemistry.

Same-format checked conversion validates and returns exact source. CJSON → MOL2
requires a corresponding graph and explicit charge/name agreement; ambiguous
or incomplete mappings refuse instead of choosing a value.

Related records:

- [checked CJSON input](../benchmarks/2026-10-22-cjson-checked-input.md)
- [source conversion](../benchmarks/2026-10-22-cjson-source-conversion.md)
- [CJSON ⇄ MOL2 names](../benchmarks/2026-10-21-cjson-name-preservation.md)

## Source-preserving document profiles

- **MOL2:** a validated same-format route retains coordinates, atom typing,
  partial charges, comments, and opaque sections. Edited graph output is a
  different contract.
- **SDF:** the complete-document route retains record order, SD fields, UTF-8
  bytes, and line endings after validating every local-profile record.
- **CML:** checked source retention preserves the original XML document. The
  separate graph/coordinate projection validates the interpreted subset and
  rejects partial or conflicting coordinate declarations. Its namespace-aware
  reader excludes foreign annotations from the graph and resolves forward IDs.
  Ordinary CML-to-CJSON conversion now checks graph/XYZ/name and local inferred H
  counts, refusing unrepresented annotations and 2D data before output.
- **V2000/V3000:** coordinate projection keeps source-order finite x/y/z values, but
  target formats retain only the fields they can represent.

## LAMMPS dump/trajectory

Rust, Python, and WASM expose bounded dump/trajectory readers and writers.
Coordinate conversion depends on declared box and coordinate style; callers
must not treat scaled, wrapped, and Cartesian positions as interchangeable.
See [language bindings](language-bindings.md)
for ownership and return-shape differences.

## Formats that never fabricate bonds

Plain XYZ and geometry-only quantum-chemistry profiles do not encode molecular
connectivity. Their readers preserve atoms and coordinates without inventing
bonds. Call a separate perception step only when that policy is appropriate for
the workflow.

For molecular formats that do carry connectivity, malformed or unsupported
bonds are errors or typed unsupported outcomes. They are not silently replaced
with single bonds.

## Format-specific references

Use these pages when the short matrix is not enough:

- [MolJSON graph input integrity](moljson-graph-input.md)
- [MOL2 hydrogen order](mol2-hydrogen-order.md) and
  [Kekulé output](mol2-kekule-bond-output.md)
- [Free Form Fractional precision and uncertainty](fract-preservation.md)
- [Ghemical GPR records](gpr-preservation.md)
- [GROMOS96 records and explicit units](gromos96-preservation.md)
- [UniChem XYZ record preservation](unixyz-preservation.md)
- [ViewMol geometry, units and fixed axes](viewmol-preservation.md)
- [CIF molecular bonds](cif-molecular-bonds.md) and
  [mmCIF chain records](mmcif-chain-records.md)
- [mmCIF numeric preservation](mmcif-numeric-preservation.md)
- [PDB atom selection](pdb-atom-selection.md),
  [model splitting](pdb-model-splitting.md), and
  [checked PDBQT output](pdbqt-checked-output.md)
  and [explicit PDBQT isotope projection](pdbqt-isotope-projection.md)
- [CML collections](cml-collection.md) and [named atoms](cml-named-atoms.md)
- [CML namespace-aware projection](cml-namespace-projection.md)
- [Checked CML to CJSON projection](cml-cjson-projection.md)
- [Extended XYZ output integrity](extxyz-output-integrity.md)
- [ChemDraw block formats](chemdraw-block.md) and
  [CDXML stereo options](cdxml-stereo-options.md)
- [CDXML bond class and direction](cdxml-bond-meaning.md)
- [ORCA Cartesian integrity](orca-cartesian-integrity.md),
  [MOPAC Cartesian](openbabel-mopac-cartesian.md),
  [DMol3](openbabel-dmol3.md), and [FHI-aims](openbabel-fhiaims.md)
- [XYZ numeric reads](xyz-numeric-read.md),
- [XYZ precision](xyz-output-precision.md),
  [per-atom data](xyz-atom-data.md), and [GRO/LAMMPS units](gro-lammps-units.md)
- [V2000 source coordinate projection](v2000-coordinate-projection.md)

The generated [Python API reference](../api/chematic.md) is authoritative for
current Python signatures. Rustdoc and TypeScript declarations remain the
binding-specific sources of truth for Rust and WASM/Node.
