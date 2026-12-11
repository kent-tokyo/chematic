# `chematic-crystal` scope

`chematic-crystal` is a structural/geometric foundation for periodic
(crystalline) materials, meant to be consumed by future higher-level
projects (`mikiwame` for explainable materials diagnostics, `gugen` for
synthesis/process planning) without those projects, or their concerns,
living in this crate.

## In scope (v0.1)

- `Lattice`: 3x3 matrix + inverse, cell-parameter constructors, volume,
  reciprocal vectors, fractional<->Cartesian conversion, validation
  (rejects `NaN`/`Infinity`/non-positive lengths/degenerate angles/singular
  and near-singular matrices).
- `FractionalCoord` / `CartesianCoord`: distinct newtypes so the two spaces
  can't be silently mixed up at a call site.
- `PeriodicSite` / `SiteSpecies` / `Occupancy`: one or more (element,
  occupancy) pairs per site, occupancy-sum validation, room for future
  disorder without a breaking change.
- `PeriodicStructure`: lattice + sites, `validate()`, coordinate wrapping,
  periodic-neighbor enumeration, diagonal supercell generation, and
  occupancy-weighted `composition()` summaries. It also provides a versioned
  deterministic exact-identity byte serialization for cache keys.
- `CompositionSummary`: deterministic atomic-number-ordered element amounts
  per stored cell. Zero-occupancy species remain explicit, and a generated
  supercell reports its expanded amount rather than normalizing to the source
  cell. Same-coordinate sites are never deduplicated.
- Exact PBC displacement/minimum-image (bounded exhaustive search derived
  from reciprocal vectors),
  verified against a from-scratch brute-force oracle, including triclinic
  cells.
- Diagonal supercells (`[nx, ny, nz]`, each `>= 1`).
- Optional `serde` feature (JSON round-trip through validated constructors,
  not raw field derives).
- `wasm32-unknown-unknown` build target.
- POSCAR/CONTCAR (VASP structure file format) read/write (`src/poscar.rs`,
  added after v0.1's initial scope) -- VASP 5 only (explicit species-name
  line required, VASP 4's implicit POTCAR-derived ordering rejected with a
  typed error), single- and 3-component scale factors, Direct/Cartesian
  coordinate modes, selective dynamics, ion velocities, and CONTCAR's
  verbatim-preserved predictor-corrector MD-restart data. No VASP
  INCAR/KPOINTS/POTCAR parsing. See `crates/chematic-crystal/src/poscar.rs`'s
  module docs for the full list of format-fidelity decisions.

## Complete molecules from crystal CIFs (`chematic-mol`)

`chematic_mol::cif_molecules` (feature `crystal`; Python
`chematic.cif_molecules`) builds whole molecules from a small-molecule
crystal CIF, outside `chematic-crystal`. It applies only the symmetry
operations written in the file (or, when it lists none, those of the space
group it declares; see [space groups](space-groups.md)),
merges images on the same site (special positions, and rows a file already
lists as symmetry-generated), keeps per disorder assembly the group with the
largest summed occupancy (or every row), bonds atoms within covalent radius
sum + 0.40 Å under periodic boundary conditions, and walks each connected
component with lattice translations so every molecule is contiguous. A
component that bonds to its own translation is reported as extended with its
periodic dimensionality (1-3) instead of as a molecule. Symmetry copies
(same multiset of asymmetric-unit rows) are reported once with their count
per cell. Bond orders, charges and stereo come from the 3D coordinates
through the conversion hub's perception, each molecule taken as neutral
overall; an isolated halogen, alkali or alkaline-earth atom becomes an ion.
Contacts to metals of groups 1-12, the lanthanides and the actinides are
dative bonds (donor to metal; metal-metal contacts are single bonds): ligand
bond orders are perceived without the metal, a donor left one bond short is
an anion, and the metal takes one positive charge per anionic donor. Outside
metals, a terminal O/S one bond short beside another terminal O/S
(carboxylate, sulfonate, perchlorate) is an anion, and any other O or N short
of valence carries hydrogens the structure did not locate. H-H contacts are
never bonds. Disorder the tags leave unresolved is settled by overlap:
partial-occupancy atoms of one disorder class whose symmetry images overlap
(or, for a negative group, would bond) keep the image of the first
operation; partial rows from different groups or untagged rows whose
occupancies add up to at most 1.05 and that overlap (closer than 0.7 of the
covalent radius sum) keep the higher occupancy (the first row on a tie);
untagged equal heteroatoms that would bond (two half-occupied water sites)
are treated the same way. Disorder about a special position (negative
disorder group) is also flagged. Only the first data block is read.


## Out of scope (v0.1) -- do not assume these exist

- Symmetry: no space-group determination from coordinates, no Wyckoff
  positions, no primitive/conventional cell conversion, no Niggli
  reduction, no spglib (or any) FFI. Deriving operations from a declared
  name, number or Hall symbol now exists in `chematic-mol`
  ([space groups](space-groups.md)), not in this crate. This still holds inside
  `chematic-crystal` itself. **Not** the same thing as *applying*
  operations a CIF already states literally in its own text: that
  capability was added in `chematic-mol` (`crates/chematic-mol/src/
  cif_symmetry.rs`, consumed by `parse_cif_periodic_structure_with_options`)
  and consumes only this crate's existing public API
  (`minimum_image`/`PeriodicSite::new`/`PeriodicStructure::new`, all
  unchanged) — `chematic-crystal` gained no new symmetry code and remains
  as scoped above.
- No CIF parser rewrite in `chematic-crystal` itself.
  `chematic_mol::cif::{parse_cif, write_cif, UnitCell}` (the original,
  non-periodic small-molecule reader) are untouched. The
  `parse_cif_structure() -> PeriodicStructure` adapter this section used
  to describe as a future sketch has since been implemented, in two
  stages, entirely inside `chematic-mol`: `parse_cif_periodic_structure`
  (see the CIF notes in this document) and, later,
  `parse_cif_periodic_structure_with_options`'s explicit
  symmetry-operation expansion described above.
- No XRD simulation, no crystal fingerprinting.
- No VASP INCAR/KPOINTS/POTCAR parsing (POSCAR/CONTCAR structure I/O is in
  scope, see above).
- No oxidation-state inference, no coordination-geometry classification.
- No DFT, no formation-energy or phase-diagram computation, no band
  structure, no phonons.
- No defect generation, no surface/slab construction.
- No materials-ML models.
- No prediction of stability, synthesizability, or any other materials
  property -- this crate stores and computes pure geometry, nothing more.
- No `mikiwame` diagnostics, no `gugen` synthesis planning -- those are
  separate crates/projects layered on top, not part of this repository's
  scope in this PR.
- No Python (`chematic-py`), WASM (`chematic-wasm`), or MCP
  (`chematic-mcp`) bindings.
- No arbitrary 3x3 integer supercell transform, only diagonal
  `[nx, ny, nz]`.
- No spatial-partitioning / cell-list neighbor-search optimization --
  correctness first, the baseline neighbor search is an exact bounded
  enumeration, not necessarily the fastest one possible.

If a task or PR touching `chematic-crystal` starts to need any of the above,
that is a signal to stop and open a new RFC rather than grow this crate's
scope inline.
