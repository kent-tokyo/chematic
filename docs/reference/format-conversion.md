# Any-to-any format conversion

`chematic convert` (CLI), `chematic.convert` (Python), `convert_formats`
(WASM) and Rust `hub_convert` convert between any two registered formats, the
way `obabel -i X -o Y` does. Format IDs follow Open Babel's names and aliases
(`g09`, `g16`, `orca`, `gamout`, `nwo`, `tmol`, `mol2`, `sdf`, `cif`, `mmcif`,
`gro`, `pqr`, `hin`, `mrv`, `alc`, `bgf`, `cssr`, `gpr`, `qcin`, `nw`, ...).
`chematic formats` (or `chematic.formats()`, `conversion_formats_json()`)
lists every ID with its aliases and whether it reads, writes or both.

```sh
chematic convert -i auto -o can dvb_gopt.log      # program sniffed from the banner
chematic convert -i xyz -o sdf water.xyz --all-frames
chematic formats --json
```

## PDB bond orders

When writing PDB, the hub Kekulizes aromatic bonds into single and double
bonds and uses repeated CONECT partners for double and triple bonds. If an
aromatic graph cannot be Kekulized, writing fails instead of converting all
of its aromatic bonds to single bonds. PDB CONECT records cannot preserve every
bond type or stereochemical annotation; use a richer format when those matter.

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
  without hydrogens are read with implicit hydrogens from bond angles and
  lengths; other formats are not (an XYZ `C O` pair stays a radical, as in
  Open Babel). Explicit atom formal charges in columns 79–80 are retained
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
- **SDF to SDF.** `convert`/`hub_convert` first validates the source with the
  hub reader, then retains its records and annotations as written. A final
  MOL record without an SDF delimiter gets one appended. This is source
  retention, not validation or interpretation of every annotation. The
  separate `hub_read` → `hub_write` graph projection and conversions to other
  formats do not provide this preservation guarantee; use the annotation-aware
  CTfile APIs when inspecting or editing S-groups and haptic annotations.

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

DALTON TD and xtb single-point outputs print no geometry.

Each structure of 45 Open Babel test molecules (`forcefield.sdf`,
`more-mmff94.sdf`, `gaff.sdf`) was written by Open Babel to a format, read back by
both tools and compared with the canonical SMILES of the source record:

| Format | chematic | Open Babel |
|---|---|---|
| alc | 36 | 37 |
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
match the source at least as often for every format except `alc` (35 vs 37),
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

