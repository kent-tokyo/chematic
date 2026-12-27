# Any-to-any format conversion

`chematic convert` (CLI), `chematic.convert` (Python), `convert_formats`
(WASM) and Rust `hub_convert` convert between any two registered formats, the
way `obabel -i X -o Y` does. Format IDs follow Open Babel's names and aliases
(`g09`, `g16`, `orca`, `gamout`, `nwo`, `tmol`, `mol2`, `sdf`, `cif`, `mmcif`,
`gro`, `pqr`, `hin`, `mrv`, `alc`, `bgf`, `cssr`, `gpr`, `qcin`, `nw`, ...).
`chematic formats` (or `chematic.formats()`, `conversion_formats_json()`)
lists every ID with its aliases and whether it reads, writes or both.

## Checked 3D MOL2 from SMILES

Rust `hub_smiles_to_mol2_3d_checked`, Python `smiles_to_mol2_3d_checked`,
and the WASM function with the same name generate a screened conformer and
check the resulting MOL2 with chematic's RDKit-compatible reader. A mismatch
or unsupported input is an error. This opt-in operation creates coordinates;
the ordinary conversion continues to produce a 2D layout when no coordinates
are supplied. Generated coordinates do not represent an experimental pose.

The geometry screen is heuristic. The read-back check uses an in-process
reader, and other MOL2 readers can assign stereo differently. Some partially
specified molecules are rejected because a 3D reader infers additional
stereocenters. This check does not establish general format interoperability.

## MOL2 loss and stereo risks

Rust `hub_convert_to_mol2_with_report`, Python
`convert_to_mol2_with_report` and WASM `convert_to_mol2_with_report_json`
return MOL2 text with one report per source structure. The report identifies
isotopes and atom maps that the hub writer does not encode, specified atom
stereo and bond directions that depend on coordinate interpretation, dative
bonds and other bond orders projected to non-exact MOL2 representations, and flat
unconfigured four-neighbor sulfur or phosphorus centers where a reader may
infer stereo. It also identifies unconfigured potential atom stereocenters
and counts unresolved potential E/Z bonds, either of which a reader may assign
from coordinates. A separate RDKit-style molecule-level field reports whether
its default stereo enumeration has multiple assignments; `null` means that
model could not analyze the source. These detectors do not cover every
stereogenic structure; the E/Z field is a count rather than a list of bond
indices. Atom and bond indices refer to the source graph before hydrogens are
added.

The report covers selected graph fields. Input parsing can already discard
metadata, and the report does not certify a round trip or cover every loss.
Coordinates may encode stereo in 3D, while a flat drawing cannot encode a
tetrahedral configuration. Different MOL2 readers can interpret the same
coordinates differently. The existing conversion APIs remain available.

## Checked MOL2 conversion for any input

The ordinary MOL2 conversion can silently lose stereo: on the first 400
SMILES of the rdkit-js 10k corpus only 307 read back stereo-exact in RDKit
2026.09.3, because a flat drawing cannot encode a tetrahedral centre. Rust
`hub_convert_to_mol2_checked`, Python `convert_to_mol2_checked` and WASM
`convert_to_mol2_checked_json` read every record back before returning it.
Each record keeps the ordinary MOL2 when chematic's RDKit-compatible reader
returns the source identity (`method: "plain_mol2"`), otherwise uses a
screened 3D MOL2 conformer (`"mol2_3d"`), otherwise a checked 2D V2000 MOL
block (`"mol_v2000"`, `format: "mol"`; refused instead when
`allow_mol_fallback` is off). Every record carries `format`, `method`, the
`reason` each earlier step was rejected, and whether the ordinary MOL2 would
have preserved the identity (`plain_mol2_preserved`, with the read-back
identity). The top-level `text` is a MOL2 file only when every record is
MOL2. On that 400-row development set: 307 plain, 57 3D MOL2, 36 V2000; all
400 read back exactly in RDKit, and the in-process verdict on the plain MOL2
agreed with RDKit on every row
([record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-08-mol2-checked-convert/README.md)). The
checks are in-process; other readers can differ, and the 3D step generates
new coordinates from the source identity.

```sh
chematic convert -i auto -o can dvb_gopt.log      # program sniffed from the banner
chematic convert -i xyz -o sdf water.xyz --all-frames
chematic formats --json
```

## PDB bond orders

When writing PDB, the hub Kekulizes aromatic bonds into single and double
bonds and uses repeated CONECT partners for double, triple and quadruple bonds.
If an aromatic graph cannot be Kekulized, writing fails. PDB CONECT cannot
represent directed dative, zero-order or query bonds, so the writer rejects
those bonds instead of converting them to single bonds. PDB does not retain
every stereochemical annotation; use a richer format when those matter.

## What the conversion does

Every reader produces the same structure: elements, an optional molecular
graph, coordinates (3D, or 2D for drawings), optional cell, partial charges,
total charge, multiplicity, energy, residue labels and properties.

- **Bonds from coordinates.** Formats without bonds (XYZ, quantum-chemistry
  outputs and PDB) get bonds from covalent radii
  (`r_i + r_j + 0.40` Å) and bond orders from repeated maximum matching
  (Edmonds blossom) over atoms with free valence, short bonds first. Nitro,
  sulfonyl, phosphoryl and quaternary-N patterns get formal charges; a stated
  negative total charge goes to atoms left one bond short. `--no-bond-perception`
  turns this off.
- **PDB.** By default the hub infers bonds from coordinates and does not use
  PDB `CONECT` records. The explicit-connectivity option described below uses
  only listed bonds. Standard amino-acid and nucleotide residues take their double bonds
  from residue templates (the RDKit `StandardPDBDoubleBond` rules). PDB files
  without hydrogens are read with implicit hydrogens from ring planarity,
  bond angles and lengths. Other coordinate formats are read the same way when
  they hold no hydrogen atom and no stated charge, and reading them as complete
  would leave a carbon short of valence or bent where it would have to be
  linear (an XYZ `C O` pair reads as methanol; `O C O` stays carbon dioxide).
  Explicit atom formal charges in columns 79–80 are retained
  and applied after inference. Blank charge fields remain unspecified, and
  inferred charges on those atoms can differ from the source intent. The
  hub JSON exposes the explicit values as `formal_charges`. This does not
  validate inferred connectivity, bond orders or stereochemistry.
- **Stereo.** Tetrahedral and double-bond stereo is read from 3D coordinates.
- **Frames.** Trajectories and optimization outputs give the last frame
  (Open Babel's behavior); `--all-frames` gives every frame.
- **Writers.** 2D-capable writers (SMILES, SDF, MOL2, CML, CDXML, CJSON) lay out
  a structure without coordinates; 3D-only writers (XYZ, PDB, input decks)
  refuse it. Single-structure formats refuse multi-structure input.
- **SDF dative bonds.** The hub writes V3000 when the graph contains a dative
  bond, retaining its direction using bond type 9. Other SDF graphs use V2000.
  In 2D V3000 output, unspecified alkene stereo is marked as unknown rather
  than inferred from the drawing.
  This does not preserve S-groups or haptic `ENDPTS` / `ATTACH` annotations;
  use the annotation-aware CTfile APIs when those fields are needed.
- **SDF to SDF.** `convert`/`hub_convert` first validates the source with the
  hub reader, then retains its records and annotations as written. A final
  MOL record without an SDF delimiter gets one appended. This is source
  retention, not validation or interpretation of every annotation. The
  separate `hub_read` → `hub_write` graph projection and conversions to other
  formats do not provide this preservation guarantee; use the annotation-aware
  CTfile APIs when inspecting or editing S-groups and haptic annotations.

## Structure inputs of periodic codes

`extxyz`, `gen`, `cell`, `pwi`, `cp2k` and `fdf` carry the atoms, the cell
and, where the format states them, the charge and multiplicity. Other input
settings are not kept, and a written deck is a starting point, not a complete
calculation input.

- `extxyz` is ASE's `Lattice=`/`Properties=` form; `exyz` is the ORCA profile.
  Energies are converted from eV.
- `cell`, `pwi` and `cp2k` need a cell to be written.
- `pwi` reads `ibrav` 0 to 4, 6 and 8. `cp2k` does not read coordinate or
  cell files referenced by the input, and `fdf` refuses `%include`.

`xdatcar`, `outcar`, `vasprun`, `aimsout` and `cp2kout` read results. They
keep geometry, cell and energy, not forces or stress. An `OUTCAR` with
machine-learned force-field steps gives its ab initio steps, or the predicted
ones when it has no other. `cp2kout` reads the coordinate tables printed in the
log; a molecular-dynamics trajectory is in CP2K's separate XYZ file.

## Exchange formats of other toolkits

- `mae` reads and writes elements, charges, coordinates, bonds, tetrahedral
  and E/Z labels, the title and structure properties. Atom properties other
  than partial charge and isotope, and non-tetrahedral metal stereo, are not
  kept. Without labels, stereo comes from the coordinates.
- `rdjson` covers the graph, stereo (including enhanced stereo groups), the
  first conformer and properties. Query and substance-group data are dropped.
  Bonds are written Kekulé without RDKit's aromaticity extension, so sanitize
  after reading it with RDKit.
- `selfies` follows the `selfies` 2.2.0 encoder and decoder with its default
  bonding constraints: one string per line, an optional name after it. It
  holds no coordinates, and refuses dummy atoms and atoms over their capacity.

## Structural biology and molecular dynamics

- `bcif` (read) takes the `atom_site`, `cell` and `symmetry` categories and
  reads them as `mmcif` does. It is binary: the text API takes base64.
- `crd` is the CHARMM CARD form, standard or `EXT`. Elements come from atom
  names, so `CA` is carbon and calcium is `CAL`.
- `lammpstrj` (read) needs an `element` or a `mass` column; a dump with only
  atom types does not say what the atoms are. Scaled coordinates include the
  box origin.

## Adjusting coordinate-based bond inference

Python `convert` and `read_structures` accept `bond_tolerance` as a finite
number in Å, added to each pair's covalent-radius sum. `None` or omission
uses the existing 0.40 Å default. A negative value tightens the cutoff;
NaN and infinities raise `ValueError`. The setting applies only when a graph
must be inferred from coordinates and bond perception is enabled. It does not
change a graph already supplied by the input format.

```python
sdf = chematic.convert(xyz_text, "xyz", "sdf", bond_tolerance=0.35)
records = chematic.read_structures(xyz_text, "xyz", bond_tolerance=0.35)
```

WASM provides `convert_formats_with_tolerance` and
`read_structures_json_with_tolerance` for the same setting; the existing
functions continue to use the default. Nonfinite values are rejected. Rust
callers can set `HubOptions::bond_tolerance` directly. Distance inference is
ambiguous, so compare the resulting graph with a trusted source where possible;
a single cutoff does not ensure correctness for every input.

## PDB explicit connectivity

Use `pdb_explicit_connectivity=True` with Python `convert` or `read_structures`,
`HubOptions::pdb_explicit_connectivity = true` in Rust, or the CLI flag
`--pdb-explicit-connectivity` to read only the explicit `CONECT` graph. WASM
exposes `convert_pdb_with_explicit_connectivity(text, output_format)`. This
choice applies regardless of `perceive_bonds`. A missing or partial CONECT list
is treated as exactly that graph, so unlisted atoms and pairs remain unbonded.
PDB files often contain partial CONECT records, particularly for proteins. Check
that the explicit graph is suitable for the intended conversion before using it.

The option uses the existing strict PDB CONECT parser. It accepts a single
unmodelled structure without alternate locations, requires explicit element
columns and valid serials, and refuses malformed or conflicting connectivity.
It does not infer stereo from coordinates or resolve extended CONECT fields.
The parser defaults cap the input at 256 MiB, 10,000 atoms, 30,000 bonds and
180,000 CONECT targets. WASM also applies its smaller input and output limits.
Non-PDB input is rejected when the option is selected. The default inference
path remains available for the wider PDB profile.

```python
import chematic
sdf = chematic.convert(pdb_text, "pdb", "sdf", pdb_explicit_connectivity=True)
```

## Accuracy against Open Babel

Canonical SMILES of every record were compared with Open Babel 3.1.0 output
(both normalized with RDKit):

| Corpus | Identical | Remaining differences |
|---|---|---|
| cclib regression outputs (220 files, 12 programs) | 199 | Open Babel gives no structure for 18 ADF outputs and garbled ones for 3 ORCA scans |
| Open Babel `test/files` structures (184 records) | 161 | Open Babel radicals on CDXML; alias expansion; wedge-only stereo cases |

Outputs of programs without a dedicated chematic parser, scored against the
molecule named by the cclib file (divinylbenzene, water, benzene, ...):

| Format | Files | chematic | Open Babel |
|---|---|---|---|
| `mopout` (MOPAC) | 6 | 6 | 6 |
| `dallog` (DALTON) | 23 | 21 | 0 |
| `gukout` (GAMESS-UK) | 17 | 17 | 13 |
| `psi4` (Psi4) | 37 | 37 | not read |
| `molcas` (OpenMolcas) | 6 | 6 | not read |
| `xtbout` (xtb optimizations) | 3 | 1 | not read |
| `acesout` (ACES II / CFOUR) | 25 | 25 | 0 (7 read, coordinates left in bohr) |
| `aoforce` (Turbomole dscf, ricc2, aoforce, job.N, ...) | 56 | 56 | 0 (extra atoms) |

DALTON TD and xtb single-point outputs print no geometry. CFOUR geometries
come from every "Coordinates (in bohr)" table, without dummy atoms (a
single atom from the integral program's nuclear list); Turbomole ones from
every "atomic coordinates" table. Of the Turbomole files, the 50 whose
last table is the final geometry match the job's `coord` file to 0.002 Å;
the other 6 are intermediate optimization cycles.

Each structure of 45 Open Babel test molecules (`forcefield.sdf`,
`more-mmff94.sdf`, `gaff.sdf`) was written by Open Babel to a format, read back by
both tools and compared with the canonical SMILES of the source record:

| Format | chematic | Open Babel |
|---|---|---|
| alc | 37 | 37 |
| bgf | 37 | 37 |
| bs | 36 | 4 |
| c3d1 / c3d2 | 36 | 33 |
| caccrt | 36 | 23 |
| cif | 36 | 33 |
| CONFIG | 36 | 0 |
| crk2d / crk3d | 37 | 13 / 17 |
| cssr | 36 | 0 |
| feat, pqs, unixyz, vmol | 36 | 33 |
| gpr, hin | 37 | 17 |
| gro, pqr | 36 | 31 |
| jin | 37 | 33 |
| mmcif | 36 | 33 |
| mrv | 43 | 42 |
| nw | 36 | 0 |
| qcin | 38 | 0 |

On the 26 of those records Open Babel could write to them: `dalmol` 20 vs 16,
`gzmat` 20 vs 16, `pcm` 19 vs 15 and `pcjson` 15 vs 0 (Open Babel writes
`atoms.aids` where PubChem has `atoms.aid`; chematic reads both).

Writers were checked the other way round: chematic and Open Babel each wrote
the same 45 records, and Open Babel read both files. Files written by chematic
match the source at least as often for every format (`alc` 37 vs 37),
and more often for `hin`, `gpr`, `crk3d` (37 vs 17) and `gro` (33 vs 31).
`pcm` (29 vs 29, MMX types as Open Babel writes them), `dalmol` and `gzmat`
(33 vs 33) are equal; Open Babel cannot read the ORCA input, LAMMPS data,
MDFF or FASTA it writes, so those were checked by chematic's own readers and
fixtures.
Chematic's SDF output also carries tetrahedral stereo from the 3D coordinates
where the source records set no stereo flags (42 vs 45 against Open Babel's
stereo-free reading).

ChemDoodle JSON (`cdjson`): Open Babel 3.1 writes atom labels as numbers and
reads back 1 of 26 of its own files; chematic reads 24 (stereo from the 3D
coordinates). Of 45 files each tool wrote, Open Babel reads 42 of chematic's
and 2 of its own. MacroModel (`mmd`) is equal both ways (19/26, 37/45).

Amber PREP (`prep`; antechamber-style residues with three dummy atoms,
internal or Cartesian rows, a charge column): Open Babel 3.1 reads none of
26 (it expects ten columns, reads every other atom row and takes the element
from the atom name, so `CA` is calcium); chematic reads all 26 and 21 give the
source's canonical SMILES, the rest being sulfinate and nitro anions that
coordinates and a net charge cannot settle. Cerius II MSI (`msi`): 25 vs 19
of 26 (Open Babel drops formal charges and numbers bonds by record order).
ABINIT output (`abinit`): of 28 ABINIT tutorial outputs chematic reads every
dataset of all 28 and Open Babel 25; on the 15 ASE 3.30 can read, positions
agree with ASE for chematic in 15 and Open Babel in 13. Cells are `acell`
times `rprim` (Open Babel and ASE leave out `acell`).

SIESTA output (`siesta`): of the 133 reference outputs in the SIESTA 5 test
suite chematic reads 132 (the remaining one is a TBtrans run with no
structure) and keeps every geometry step; Open Babel 3.1 gives a structure
for 19, 12 of them right (it counts floating-orbital sites as atoms, loses
the elements of one and does not convert Bohr in another). GULP output
(`got`): of 5 published outputs (pymatgen, PDielec and sisl test files) the
interatomic distances agree for both tools in 4; Open Babel writes `*` for
every element of the fifth. Cores are atoms and shells are not.

VASP POSCAR / CONTCAR (`vasp`, aliases `poscar`, `contcar`; files named
`POSCAR*` or `CONTCAR*` are detected): VASP 5 species lines (also wrapped
over several lines, and `Fe_pv` or `Fe/hash` labels), VASP 4 files with the
species on the comment line (words or a formula) or after each coordinate
row, single, negative-volume or per-axis scale factors, selective dynamics
and CONTCAR velocity blocks. Written as VASP 5 with Cartesian coordinates,
atoms grouped by element. Of the 81 POSCAR/CONTCAR files in
pymatgen-test-files that ASE 3.30 reads, element order and positions agree
with ASE for chematic in 81 and Open Babel 3.1 in 80 (it misses a VASP 4
file whose comment line is a formula); written back and read by ASE, 81 vs
79. chematic also reads the wrapped species file ASE refuses.

Quantum-chemistry input decks: GAMESS (`inp`, alias `gamin`; C1 `$DATA`,
`UNITS=BOHR`, `ICHARG`/`MULT`), GAMESS-UK (`gukin`; `geometry` block in Å
or bohr, `charge`/`mult`) and MOPAC internal coordinates (`mopin`) are read
and written; Molpro (`mp`), MPQC (`mpqcin`), ADF (`adf`) and ACES II
(`acesin`) are written. Every deck states the charge and multiplicity of the
structure (the stated value, else the sum of formal charges), unrestricted
where the program needs it. Of 399 RDKit-embedded corpus molecules, 9 are
ions or radicals: chematic's decks state the right charge and multiplicity
for all 9 in every format, Open Babel 3.1's only in `adf` and `gjf` (its
`inp`, `gukin`, `mopin`, `mp` and `mpqcin` decks describe the neutral
singlet). Reading back the 45 force-field records Open Babel wrote: `inp`,
`gukin` and `mopin` 36 vs 33 each; written by each tool and read by Open
Babel: 33 vs 33.

Tripos MOL2 (`mol2`) is written with every hydrogen as an atom (placed
from the heavy-atom coordinates, in the plane for a drawing), SYBYL atom
types (`C.ar`, `N.am`, `N.pl3`, `O.co2`, `S.O2`, `C.cat`, ...), Kekulé bond
orders (aromatic rings keep their `.ar` atom types) and `am` amide bonds;
readers such as RDKit and Open Babel take hydrogen counts and charges from
those. Of 400 drug-like SMILES written to MOL2 and read by RDKit 2026.09.3,
400 come back right (Open Babel 3.1's `-h --gen2D` MOL2: 230); from
RDKit-embedded 3D input with stereo, 389 (Open Babel: 228). Open Babel reads
chematic's files as well as its own (400 and 397).

Stereo in the 2D drawing formats: CML is written with `atomParity` for
tetrahedral centres (including sulfoxides) and `bondStereo` C/T for double
bonds in Open Babel's convention, plus W/H wedges when it holds a drawing
(Open Babel reads only those when 2D coordinates are present), with
Kekulé bonds; the hub reads `atomParity` and C/T back. MRV and KET are
written with wedges and with double bonds that have no declared E/Z marked
"either" (MRV `conventionValue="3"`, KET stereo 3) when chematic draws the
structure, and both are read back. Of 400 drug-like molecules from SMILES,
written and read back with stereo intact: CML 399 (read by Open Babel;
Open Babel's own 2D CML 327), MRV 400 (read by RDKit), CDXML 400 (Open
Babel's 327), SDF 400 (Open Babel 400).

Reactions: MDL RXN (`rxn`, V2000 read and write, V3000 read) and reaction
SMILES (`rsmi`, one reaction per line with an optional CXSMILES stereo-group
field and a title). A reaction travels through the hub as its components,
each tagged with the SD properties `reaction` (number), `reaction_role`
(`reactant`, `agent` or `product`) and `reaction_title`, so an SDF written
from a reaction can be written as a reaction again; structures without the
tags are refused. RXN agents follow the products and are counted in the
third count-line field. On the 5,007 USPTO-50k test reactions written by
RDKit 2026.09.3 as RXN and compared with RDKit's own reading: chematic reads
all 5,007 with atom maps, Open Babel 3.1 none (it drops the maps) and 4,789
ignoring maps; RXN rewritten by each tool and read by RDKit: 5,007 vs 0 with
maps, 5,007 vs 4,816 without; reaction SMILES to RXN: 5,007 for chematic,
while Open Babel's wheel converts none.

CML reactions (`cmlr`, read and write; detected from a `<reaction>` in a
CML file): any number of reactions, molecules inline or referenced from a
`<moleculeList>` as Open Babel writes them, `<spectator>`, `<agent>` and
`<substance>` read as agents and written as a `<spectatorList>`, and atom
maps as Marvin's `mrvMap` attribute (CML has none of its own). The title is
the reaction's `title`, else its `id`, which is what Open Babel reads. This
is the hub's path; [`parse_cml_reaction`](cml-reaction.md) remains the
strict single-reaction API. CML without coordinates is written without
them, as Open Babel does: a laid-out drawing would fix the E/Z of every
undeclared double bond for the reader. On the first 1,000 USPTO-50k test
reactions, written and read back: chematic 1,000 with atom maps, Open Babel
993 without (it keeps none); each reading the other's files: 993 both ways.

ChemDraw binary CDX (`cdx`, read and write): the CDXML object tree with
binary tags, translated to CDXML and back so the CDXML reader and writer
serve both. Pages, groups, fragments, nodes, bonds and text are kept;
graphics, arrows and reaction steps are left out. Use the byte API
(`hub_read_bytes`, `hub_write_bytes`, `hub_convert_bytes`) or the CLI for
files; the text API reads and writes CDX as base64. `cdx_to_cdxml` and
`cdxml_to_cdx` expose the translation. ChemDraw output (CDXML and CDX) has
wedges only at stereocentres, Kekulé rings and hydrogen counts on labelled
atoms. Checks: 400 drug-like molecules written by RDKit 2026.09.3 as CDXML
and encoded as CDX are read by RDKit exactly as the CDXML (400/400), by
chematic with stereo 400 and by Open Babel 3.1 56; CDX written by chematic
is read correctly by RDKit 400 and Open Babel 399. RDKit's 119 ChemDraw
test files (USPTO patent drawings, mostly Markush): RDKit reads the CDXML
translation of 42 of the 49 it reads as it reads the CDX; the rest are
generic groups and abbreviations, which the CDXML reader refuses rather
than guesses.

ChemDraw connection tables (`ct`, read and write): title, counts, `x y z
symbol` atoms and `a b order` bonds in 3-character columns (so atom
numbers above 99 are read as Open Babel writes them). The table has no
charges: an N or O with one bond too many, or a three-coordinate S with a
terminal O, is read as the cation, and a terminal O or N on it as the
anion. Flat tables are drawings and give E/Z. Open Babel's own CT files for
400 drug-like molecules: chematic reads 397 with E/Z (tetrahedral stereo
has no field), Open Babel none (it leaves every atom without hydrogens).

GROMOS96 (`gr96`, alias `g96`, read and write) in nm, as GROMOS and
GROMACS read it: `TITLE`, `POSITION` (one structure per block) and a
rectangular `BOX`. Open Babel writes Å unless given `-xn`.

SVG (`svg`, write): one structure on its own, several in a grid, and the
components of one reaction as a scheme; wedges and E/Z drawn on the file's
own 2D coordinates when it has them, else on a new layout.

Fingerprints and reports (write only): `fps` is chemfp's FPS format with
RDKit's Morgan fingerprint (radius 2, 2048 bits, the same bits as RDKit),
one record per structure named by its title (`mol1`, `mol2`... when it has
none). `fpt` lists, as Open Babel does, the Tanimoto similarity of every
structure to the first on those bits. `molreport` is Open Babel's molecule
report: title, formula (charge as repeated signs), mass, one `ATOM:` line
per atom with Open Babel's atom type, hybridization and Gasteiger charge
(RDKit's values), and one `BOND:` line per Kekulé bond. On 400 drug-like
molecules the formula matches Open Babel 3.1 for all 400 and every atom
type for 395; Gasteiger charges and some hybridizations (phenol oxygen,
for example) follow RDKit rather than Open Babel.

Descriptors and text (write only), as Open Babel writes them: `mna` lists
each atom's Multilevel Neighborhoods of Atoms descriptor (level 2, with
hydrogens, `-` for atoms outside rings, molecules separated by `$$$$`);
`mpd` gives MolPrint2D environments (each heavy atom's Open Babel type
number and the types one and two bonds away); `fix` is SMILES with the
input atom order and no title; `txt` writes titles; `nul` writes nothing;
`box` gives the corners of the first structure's bounding box, 1 Å clear
of every atom, as PDB records; `report` lists formula, masses, the
interatomic distance matrix, Gasteiger charges, bond angles and torsions.
Structures without coordinates are laid out in 2D first. Against Open Babel
3.1 on 400 drug-like molecules: `mna` identical for 397, `mpd` for 395 (the
rest are atom types Open Babel assigns differently), `txt` for 400; `fix`
keeps the input atom order for 400 (Open Babel 367). On 120 of them
embedded in 3D: `box` identical; `report` distances, angles and torsions
identical for 120 (molecular weights use RDKit's atomic weights, and Open
Babel's broken `CHIRAL ATOMS` section is left out).

Older program formats, as Open Babel writes them: CAChe MolStruct (`cac`,
alias `cache`; atoms, Kekulé bonds and their connectors), XED (`xed`; XED
atom types and the source's partial charges), Fenske-Hall Z-matrices
(`fh`; bonded references first, torsions 0-360°, Open Babel's fixed
columns), MSMS input (`msms`; coordinates and van der Waals radii, 1.1 Å
for hydrogen) and Culgi object files (`cof`, read and write: element-
numbered atom names, partial charges, bond orders with 1.5 for aromatic
bonds, `formalq` formal charges). A Culgi file without `formalq` lines
gets onium charges from valence and pyridinium-like charges from what its
aromatic rings need to be kekulized; one without hydrogen atoms gets
implicit hydrogens. On 120 drug-like molecules embedded in 3D by RDKit:
`cac` identical to Open Babel 3.1 for 120, `xed` for 119 (an azide atom
type), `cof` for 120 apart from charge values, `msms` for 116 (Open Babel
uses 1.83 Å for bromine, chematic Bondi's 1.85 Å); `fh` rebuilds every
interatomic distance within 0.05 Å for 120 (Open Babel 119); Open Babel's
`cof` files are read correctly for 119 (Open Babel 119) and Open Babel
reads chematic's for 119.

ZINDO input (`zin`, write): Open Babel's INDO/S deck with coordinates and
atomic numbers; the electron count is the valence electrons (s and p, plus d
for transition metals) less the charge, a closed-shell ion is written as RHF
and anything else as ROHF with the structure's multiplicity, and the CI
window never starts below orbital 1. Identical to Open Babel 3.1 for 117 of
120 RDKit-embedded drug-like molecules; the 3 others contain iodine, which
Open Babel gives no valence electrons.

InChI comparison (`k`, write; needs `native-inchi`): each structure's InChI
and title, then for every later structure whether it matches the first, or
the first InChI layer where it differs (connection table, hydrogens,
charge, protons, double-bond or sp3 stereo, isotopes), worded as Open Babel
does. Identical to Open Babel on 400 molecules and on 11 pairs that differ
in each layer.

Surfaces (`pointcloud`, `stl`, write; need coordinates): van der Waals radii
(1.1 Å for hydrogen). `pointcloud` places about one point per Å² on each
atom sphere on a Fibonacci lattice and keeps the points no other atom
buries, so the output is reproducible (Open Babel's points are random and
denser). `stl` is a binary STL with one 1,280-triangle sphere per atom and
outward facet normals (Open Babel writes about 20,000 triangles per atom
with zero normals).

Reaction InChI (`rinchi`, write; needs `native-inchi`): RInChI 1.00 of each
reaction, from the standard InChIs of its components: each side sorted and
joined with `!`, the two sides in string order with `/d+` when the
reactants come first and `/d-` when the products do, agents as a third
group. Identical to Open Babel 3.1 for all 5,007 USPTO-50k reactions tested.

POV-Ray (`pov`, write): one self-contained POV-Ray 3.7 scene of every
structure, ball and stick, with camera and lights set around it (Open
Babel's file needs its `babel_povray3.inc`). Balls are a quarter of the van
der Waals radius; bonds are split at the middle into the two atoms'
colours, thicker for double and triple bonds. POV-Ray's axes are
left-handed, so z is negated to keep the structure's handedness.

Depictions (`paint`, `png`, write): the same 2D drawing as the SVG writer,
as Open Babel's painter commands (`NewCanvas`, `SetPenColor`, `DrawLine`,
`DrawPolygon`, `SetFontSize`, `DrawText`, y down) or as a PNG of one
structure. `stl` and `png` are binary: the bytes API (`hub_write_bytes`,
`hub_convert_bytes`) and the CLI write them as they are, the text API as
base64.

InChI (`inchi` read and write, `inchikey` write): one structure per
`InChI=` line, text after it is the title (written after a tab, which Open
Babel reads), `AuxInfo=` and `InChIKey=` lines are skipped. Reading uses
chematic's own InChI parser and works in every build; writing gives standard
InChI and InChIKey from the vendored IUPAC library, so it needs the
`native-inchi` feature (on by default in the CLI and in the Python wheels;
not in WASM). For 3D input the coordinates go to the library as well, as
RDKit and Open Babel pass them. Against RDKit 2026.09.3 on 1,000 molecules
of the rdkit-js 10k corpus: InChI read back to SMILES 1,000 vs 1,000 for
Open Babel 3.1; 2D SDF to InChI and InChIKey 997 vs 997; RDKit-embedded 3D
SDF 399 vs 399; the same 399 as bare XYZ (bonds and charges perceived from
coordinates) 381 vs 359, and every XYZ that chematic misses Open Babel
misses too.


The records both tools miss are zwitterions and nitro/oxime anions written to
formats that carry no formal charges.

Reading is tolerant where Open Babel's own output departs from the strict
format profiles: Cartesian coordinates under `_atom_site_fract_*` in a CIF
without a cell, CML written as `.mrv`, full NWChem and Jaguar decks, PQR with
free-format charge columns, CAR space-group symbols and extended DL_POLY
headers. A bond network through metals (ionic crystals, frameworks) is written
as Kekulé SMILES without aromaticity perception.

Format-specific APIs remain the route when source-exact preservation matters;
see the [format capability matrix](format-capabilities.md).

The comparison is reproducible with `scripts/validation/hub_multi_vs_ob.py`
(per-record SMILES of real files: lines of `format path` on stdin) and
`scripts/validation/hub_gen_vs_ob.py OUTDIR FORMATS SDF...` (Open Babel writes,
both tools read back), with `HUB_CONVERT` pointing at
`cargo build --release -p chematic-mol --example hub_convert` and `OBABEL` at
Open Babel 3.1.0 (`pip install openbabel-wheel`) next to RDKit.

## PDB field limits

The hub's PDB writer checks the fixed-width fields before writing. It rejects
more than 99,999 atoms in a structure, more than 9,999 models, non-finite or
out-of-range 8.3 coordinates (including overflow after rounding), formal
charges outside -9 through +9, and residue identifiers or names that do not
fit their PDB columns. Residue labels must be printable ASCII. It also rejects
inconsistent graph, element, coordinate or residue counts rather than
silently truncating or indexing the wrong atom. Use a format with wider fields
when the input cannot be represented in PDB. These checks do not guarantee
that all molecular properties survive PDB conversion.

