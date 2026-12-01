# PubChem compound JSON

`chematic_mol::pubchem_json` reads PubChem compound records in JSON
(`{"PC_Compounds": [...]}`, as PubChem's PUG REST serves them), Open
Babel's `pcjson` format.

| Rust | Python | WASM |
|---|---|---|
| `parse_pubchem_json(text)` → `Vec<PubchemCompound>` | `parse_pubchem_json(text)` → list of dicts | `parse_pubchem_json_json(text)` |
| `write_pubchem_json(records)` → JSON | `write_pubchem_json(records)` | `write_pubchem_json_json(records_json)` |
| `PubchemCompound::to_molecule()` → `Molecule` | `smiles` key | `smiles` key |

## What is read

Both spellings PubChem uses read: enum codes as numbers (`"element": [8,
6]`, `"order": [1, 2]`) or as names (`"element": ["o", "c"]`, `"order":
["single", "double"]`, `"type": ["twod"]`). Per compound:

- the CID (`id.id.cid`);
- atoms: id, atomic number (none for PubChem's lone pair, R group, dummy
  and any-atom codes), formal charge, isotope and radical code;
- bonds: the two atom ids and the PubChem order code (1-4 single to
  quadruple, 5 dative, 6 complex, 7 ionic, 255 unknown);
- the total charge;
- every conformer of every coordinate set, as positions in atom order,
  marked 2D or 3D;
- the compound object itself (`source`), so stereo, properties, counts and
  drawing styles stay available.

Atom ids must be unique, bonds must join two different atoms once, and a
conformer must place every atom; anything else is refused with the
compound index. A file may also hold a single compound object.

`to_molecule` builds a chematic molecule (all hydrogens are explicit
atoms in PubChem records, so none are added): dative bonds stay dative,
complex and ionic bonds become zero-order bonds, atoms without an element
become wildcards. Bonds of unknown order are refused. Stereo blocks are
not applied. The bindings add `smiles` (or `molecule_error`).

The writer permits coordinate edits to existing conformers and retains the other
fields from each supplied `source` object. It refuses changes to atom identity,
bonds, charge, conformer count or dimension, non-finite coordinates, and
adding an absent coordinate axis. It emits a `PC_Compounds` envelope; it does
not preserve the original JSON byte layout or outer envelope metadata. The
source object is the baseline, so callers must retain it when editing records.

## Checked against PubChem and Open Babel

`scripts/validation/pubchem_json_files.py` reads 187 PubChem compound
files from 63 GitHub repositories. The record is
[pubchem-json-files-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/pubchem-json-files-2026-12-01.md):
all 187 read; on the 122 compounds whose record carries PubChem's own
connectivity SMILES, chematic's molecule has the same RDKit canonical
SMILES on all 122; Open Babel 3.1.0 gives the same elements, charges,
bonds and coordinates on all 171 compounds compared.
