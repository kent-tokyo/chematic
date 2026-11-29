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

## Scope

- The file readers do not yet return `AnnotatedMolecule`; build one from a
  parsed molecule and copy the record's fields in.
- `insert_molecule` keeps the receiver's molecule properties and SMILES
  ring-closure parse order; the inserted document's are not merged.
- S-group fields are copied verbatim; field text that itself encodes atom
  indices (for example some CTfile `SAP` payloads) is not rewritten. Store
  members in `atoms` / `bonds` instead.
