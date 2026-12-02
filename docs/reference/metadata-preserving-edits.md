# Metadata-preserving graph edits

`chematic_core::annotated::AnnotatedMolecule` is the native Rust edit API for
a molecule together with the document data that editors carry beside the
graph:

| Data | Stored as | Follows |
|---|---|---|
| Molecule properties (`_Name`, SD fields, …) | ordered `(key, value)` list | the document |
| Atom / bond properties | ordered list per atom / bond | its atom / bond |
| Coordinates | any number of 2D or 3D conformers, one point per atom | its atom |
| S-groups | kind, atom and bond members, parent, fields | its members |
| Source references | `(input, index)` per atom and bond | its atom / bond |
| Atom maps, caller tags, wildcard labels, chirality frames, enhanced stereo groups, bond direction markers | `Molecule` graph metadata | its atom / bond |

## Contract

RDKit's `RenumberAtoms` builds a new molecule, so molecule-level user
properties and S-groups are lost on *any* reorder, including an identity
permutation; COSMolKit 0.6.4 (PR #16) copies that behaviour. Chematic's
native edits never drop data silently:

1. Molecule properties are kept, in order.
2. Every surviving atom keeps its properties, coordinates in every conformer,
   source reference and graph metadata; every surviving bond keeps its
   properties, source reference and stereo markers.
3. S-group members are remapped. An S-group is removed only when the edit
   removes **all** of its atom and bond members, and its old index is listed in
   `EditOutcome::dropped_sgroups`. A child whose parent was removed is
   re-attached to the nearest surviving ancestor.
4. Edits are failure-atomic. The `&self` editors return a new document; the
   `apply_*` editors validate first and leave the receiver unchanged on `Err`.
5. Derived perception caches (rings, aromaticity, …) are not metadata and are
   recomputed after every edit. No sanitization runs.

| Edit | Method | Index map |
|---|---|---|
| Permute atoms (`new_order[new] = old`) | `renumber_atoms` / `apply_renumber_atoms` | bonds unchanged |
| Delete atoms and their bonds | `remove_atoms` / `apply_remove_atoms` | survivors keep relative order |
| Delete bonds | `remove_bonds` / `apply_remove_bonds` | survivors keep relative order |
| Extract an induced sub-graph | `extract_atoms` | source references still name the original atoms |
| Insert another document as a fragment | `insert_molecule` / `apply_insert_molecule` | inserted indices shifted; both sides need the same conformer layout |
| Replace an atom's chemistry | `replace_atom` / `apply_replace_atom` | index unchanged; the chiral frame is kept only while the new atom is chiral |

Each structural edit returns an `EditOutcome` whose `map` gives the new index
of every old atom and bond (`None` when removed). The graph-only primitives
`Molecule::retain_atoms`, `Molecule::append_molecule` and
`Molecule::with_atom_replaced` are public for callers that manage their own
sidecars.

```rust
use chematic_core::annotated::{AnnotatedMolecule, Conformer, SGroup};
use chematic_core::AtomIdx;

let mol = chematic_smiles::parse("CC(=O)O").unwrap();
let mut doc = AnnotatedMolecule::new(mol, 0);
doc.set_property("_Name", "acetic acid");
doc.set_atom_property(AtomIdx(2), "label", "carbonyl O");
doc.add_conformer(Conformer { is_3d: false, points: vec![[0.0; 3]; 4] }).unwrap();
doc.add_sgroup(SGroup {
    kind: "SUP".into(),
    atoms: vec![AtomIdx(1), AtomIdx(2), AtomIdx(3)],
    bonds: vec![],
    parent: None,
    fields: vec![("label".into(), "COOH".into())],
}).unwrap();

let (same, _) = doc.renumber_atoms(&[AtomIdx(0), AtomIdx(1), AtomIdx(2), AtomIdx(3)]).unwrap();
assert_eq!(same.property("_Name"), Some("acetic acid")); // RDKit drops this
assert_eq!(same.sgroups().len(), 1);                       // RDKit drops this

let (moved, outcome) = doc.renumber_atoms(&[AtomIdx(3), AtomIdx(2), AtomIdx(1), AtomIdx(0)]).unwrap();
let o = outcome.map.atom(AtomIdx(2)).unwrap();
assert_eq!(moved.atom_property(o, "label"), Some("carbonyl O"));
assert_eq!(moved.atom_source(o).unwrap().index, 2);
```

## Python and JavaScript

Python `chematic.AnnotatedMol` and WASM/npm `AnnotatedMolHandle` wrap the same
type. Edits return a new object and leave the receiver unchanged.

```python
import chematic
doc = chematic.AnnotatedMol(chematic.from_smiles("CC(=O)O"))
doc.set_property("_Name", "acetic acid")
doc.set_atom_property(2, "label", "carbonyl O")
doc.add_sgroup("SUP", [1, 2, 3], fields=[("label", "COOH")])
moved, outcome = doc.renumber_atoms([3, 2, 1, 0])
assert moved.atom_properties(outcome["atom_map"][2]) == [("label", "carbonyl O")]
assert moved.mol.GetProp("_Name") == "acetic acid"
```

```js
const doc = new AnnotatedMolHandle(parse_smiles("CC(=O)O"), 0);
doc.set_property("_Name", "acetic acid");
doc.add_sgroup_json('{"kind":"SUP","atoms":[1,2,3],"fields":[["label","COOH"]]}');
const moved = doc.renumber_atoms(new Uint32Array([3, 2, 1, 0]));
JSON.parse(moved.last_edit_json()).atom_map; // [3, 2, 1, 0]
```

| Rust | Python `AnnotatedMol` | WASM `AnnotatedMolHandle` |
|---|---|---|
| `AnnotatedMolecule::new(mol, input)` | `AnnotatedMol(mol, input=0)` (copies `mol`'s properties, sorted by key) | `new AnnotatedMolHandle(mol, input)` |
| `molecule()` | `.mol` (a `Mol` carrying the molecule properties) | `molecule()` |
| properties | `properties`, `get_property`, `set_property`, `atom_properties`, `set_atom_property`, `bond_properties`, `set_bond_property` | `properties_json`, `property`, `set_property`, `atom_properties_json`, `set_atom_property`, `bond_properties_json`, `set_bond_property` |
| conformers | `add_conformer(points, is_3d=True)`, `conformers` | `add_conformer(flat_xyz, is_3d)`, `conformers_json` |
| S-groups | `add_sgroup(kind, atoms, bonds=(), parent=None, fields=())`, `sgroups` | `add_sgroup_json`, `sgroups_json` |
| sources | `atom_source`, `bond_source` | `sources_json` |
| edits | return `(AnnotatedMol, {"atom_map", "bond_map", "dropped_sgroups"})` | return a handle; its `last_edit_json()` has the maps |
| `replace_atom` | `replace_atom_element(idx, symbol)` | `replace_atom_element(idx, symbol)` |

## Verification

`crates/chematic-core/tests/annotated_edit_contract.rs` checks, on 400 seeded
random graphs carrying every kind of annotation:

- identity permutation is a no-op;
- `renumber(p)` then `renumber(p⁻¹)` restores the document exactly;
- `renumber(p)` then `renumber(q)` equals `renumber(p∘q)`;
- `remove_atoms(S)` equals `extract_atoms(complement of S)`, and removal
  commutes with renumbering;
- `insert_molecule(B)` then removing B's atoms restores the document;
- after random sequences of edits, every atom and bond still carries the
  annotations, coordinates and stereo markers of the original object its
  source reference names, and chirality frames name only current neighbours;
- refused edits leave the document unchanged;
- `Molecule::retain_atoms` agrees with `renumber_atoms` and
  `with_atom_removed`.

`crates/chematic-py/tests/test_annotated_edits.py` and the `annotated`
tests in `chematic-wasm` repeat the identity, round-trip, removal/extraction,
insertion and refusal checks through each binding.

`crates/chematic-smiles/tests/annotated_edit_invariance.rs` checks that
permutations and insert/remove round trips leave the canonical SMILES of a
stereo corpus (tetrahedral, E/Z, allene, square-planar, trigonal-bipyramidal,
atom-mapped) unchanged.

## Files: read, edit, save

`chematic_mol::annotated_io` connects the editor to CTfile and CDXML, so a
document can be loaded, edited and saved without losing what the file
carried:

```rust
use chematic_core::AtomIdx;
use chematic_mol::MolFormat;
use chematic_mol::annotated_io::{read_annotated_mol, write_annotated_mol};

let doc = read_annotated_mol(&molblock, 0)?;               // V2000 or V3000
let n = doc.molecule().atom_count() as u32;
let order: Vec<AtomIdx> = (0..n).rev().map(AtomIdx).collect();
let (moved, _) = doc.renumber_atoms(&order)?;
let written = write_annotated_mol(&moved, MolFormat::V3000)?;
assert!(written.omitted.is_empty());                      // nothing dropped
```

| Function | Reads / writes |
|---|---|
| `read_annotated_mol(text, input)` / `write_annotated_mol(doc, MolFormat)` | one MOL block, V2000 or V3000 |
| `read_annotated_sdf(text)` / `write_annotated_sdf(docs, MolFormat)` | SD files; record `i` gets source input `i`, SD data items are molecule properties in file order |
| `read_annotated_cdxml(text)` / `write_annotated_cdxml(doc)` | CDXML; expanded abbreviations become `SUP` S-groups with their `LABEL` |
| `chematic_mol::fasta::{read_annotated_fasta(text, flavor, input), write_annotated_fasta(docs)}` | FASTA; every record becomes an all-atom peptide/RNA/DNA whose atoms carry `pdb:atom_name`, `pdb:residue_name`, `pdb:residue_number`, `pdb:chain_id`; the header is `_Name`. See [FASTA sequences](fasta-sequences.md) |

| File data | Document |
|---|---|
| MOL header name / comment | properties `_Name` / `_MolFileComments` |
| atom block coordinates | one conformer, 3D when the atom block is not flat |
| V2000 `M  STY`/`SAL`/`SBL`/`SPL`/`SMT`/`SCN`/`SST`/`SLB`/`SNC`/`SBT`/`SDI`/`SDS`/`SCL`/`SDT`/`SDD`/`SCD`/`SED` | `SGroup` kind, members, parent and fields under the V3000 keyword names (`LABEL`, `MULT`, `CONNECT`, `SUBTYPE`, `EXTINDEX`, `COMPNO`, `BRKTYP`, `BRKXYZ`, `ESTATE`, `CLASS`, `FIELDNAME`, `FIELDTYPE`, `FIELDINFO`, `QUERYTYPE`, `QUERYOP`, `FIELDDISP`, `FIELDDATA`) |
| V3000 `SGROUP` block | the same `SGroup`s; source atom and bond ids, including non-contiguous ones, are mapped to indices |
| `SAP`, `PATOMS`/`SPA`, `CSTATE`/`SBV`, `XBCORR`/`CRS`, `XBHEAD`, `CBONDS` | `SGroupIndexField`s, renumbered by every edit |
| other V3000 atom / bond attributes | atom / bond property `ctfile:v3000` |
| V3000 haptic `ENDPTS` | bond property `ctfile:endpts`, as source atom indices |
| file position of every atom and bond | `SourceRef (input, index)` |

Python and WASM have the same readers and writers. Writers return the text
and the omissions as strings such as `"sgroup 2 field FIELDTYPE"`:

```python
doc = AnnotatedMol.from_molblock(molblock)          # also from_sdf, from_cdxml
moved, outcome = doc.renumber_atoms(order)
text, omitted = moved.to_molblock(v3000=True)       # AnnotatedMol.to_sdf(docs), to_cdxml()
moved.sgroup_index_fields(0)                         # [(key, atoms, bonds, text)]
```

```js
const doc = AnnotatedMolHandle.from_molblock(molblock, 0); // from_sdf, from_cdxml
const { text, omitted } = JSON.parse(doc.to_molblock_json(true));
JSON.parse(doc.sgroup_index_fields_json(0));             // [{key, atoms, bonds, text}]
```

### S-group fields that name atoms

`AnnotatedMolecule::add_sgroup_index_field` attaches a field whose value is a
list of atoms and bonds, for example an attachment point (`SAP`: attachment
atom, leaving atom, id). Edits renumber these lists together with the graph.
References are positional: when an edit removes a referenced atom, its slot
becomes `None` instead of shifting later entries, so the pair keeps its
meaning. The writers then write a removed leaving atom as `0`, leave out an
attachment point or `CSTATE` whose anchor was removed, and drop removed
entries from lists, reporting each case.

### What a write reports

Every writer returns the text plus `omitted`, the list of what the target
format cannot hold: conformers after the first, an index reference whose atom
an edit removed, a V3000-only key in a V2000 file (and `FIELDTYPE`, which has
no V3000 keyword), atom and bond properties other than the `ctfile:` keys, and
in CDXML every S-group and property. An empty list means the file carries the
whole document.

MOL blocks report each molecule property that cannot be written as a header.
The SDF writer writes representable molecule properties as SD data items and
reports omissions by record index. Empty property names, names containing
`<`, `>`, CR or LF, and values containing a blank line, a line-ending CR, or
an SDF record delimiter cannot be preserved as data items and are reported.
An empty value is supported. If the MOL title is shortened or changed by the
80-byte title rule, or the comment contains a line break, the corresponding
header property is reported too.

For an RDKit `SDMolSupplier` / `SDWriter` workflow, the annotated API retains
the file's metadata through edits:

```python
from pathlib import Path
from chematic import AnnotatedMol

docs = AnnotatedMol.from_sdf(Path("input.sdf").read_text(encoding="utf-8"))
text, omitted = AnnotatedMol.to_sdf(docs, v3000=True)
if omitted:
    raise ValueError(f"SDF fields could not be preserved: {omitted}")
Path("output.sdf").write_text(text, encoding="utf-8")
```

Inspect each `(record_index, reason)` if the application permits a lossy
write. `to_molblock()` returns a flat list of omissions for one document.

Also reported: a V2000 `M  SDI` bracket whose coordinates do not fit the
`F10.4` columns, and a `PATOMS`, `CBONDS` or `XBHEAD` list that lost entries
to an edit. A molecule with more than 999 atoms or bonds is written as V3000
even when V2000 is requested, as RDKit's `MolToMolBlock` does, because the
V2000 counts line cannot hold it. An S-group without atoms (a DAT group on the
whole molecule) is written with `ATOMS=(0)`. Double bonds without declared
E/Z are written "either" (V2000 stereo 3, V3000 `CFG=2`): the coordinates come
from the file, and a reader would otherwise take E/Z from the drawing.

### Independent check with RDKit

`scripts/validation/annotated_ctfile_rdkit_check.py` reverses the atom order
of each fixture in `crates/chematic-mol/tests/fixtures/annotated/` with
chematic, writes V2000 and V3000, and reads the original and both outputs
with RDKit. Type, members, crossing bonds, parent, attachment points,
`CSTATE` bonds and vectors, brackets, parent atoms and string properties all
match once atom indices are mapped through the permutation
(`validation/results/annotated-ctfile-rdkit-2026-11-29.json`, RDKit
2026.09.2, 7 S-groups × 2 formats). RDKit's own writer leaves haptic
`ENDPTS` atom ids unchanged when its reader renumbers non-contiguous atom
ids; chematic rewrites them.

### Third-party files

`scripts/validation/annotated_io_real_files.py` runs the same read, edit,
write and re-read cycle on every MOL, SD and CDXML file under the RDKit and
Indigo test-data trees, and checks that everything that does not survive is
named in `omitted`. Results and the issues it found are in
[the 2026-11-30 record](https://github.com/kent-tokyo/chematic/blob/main/validation/annotated-io-real-files-2026-11-30.md).
The [2026-12-01 property audit](https://github.com/kent-tokyo/chematic/blob/main/validation/annotated-sdf-omissions-2026-12-01.md)
also compares the published wheel with this change and records remaining
S-group and atom-property losses.

`crates/chematic-mol/tests/annotated_io_roundtrip.rs` checks V2000 and V3000
self round trips, cross-format conversion, 200 seeded sequences of
renumbering and deletion followed by a file round trip, SDF data item order,
CDXML abbreviations, line continuation and refusal of malformed S-groups.

## Scope

- `insert_molecule` keeps the receiver's molecule properties and SMILES
  ring-closure parse order; the inserted document's are not merged.
- S-group fields other than the index fields above are copied verbatim.
  Vendor V2000 `M  S**` lines without a V3000 keyword are kept as
  `V2000:XXX` fields and written back only to V2000.
- CDXML coordinates are kept in CDXML page units with Y pointing down, as
  `parse_cdxml_all` returns them; the minimal CDXML writer has no S-groups,
  so abbreviations are written expanded and reported.
- A repeated SD data item name keeps its last value.
