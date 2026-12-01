# Chem3D Cartesian

`chematic_mol::chem3d` reads and writes Chem3D Cartesian files, Open
Babel's `c3d1` and `c3d2` formats. The two share one layout and differ
only in the atom type numbering (MM2 types in `c3d1`, Chem3D's own in
`c3d2`); the number is kept as written.

| Rust | Python | WASM |
|---|---|---|
| `parse_chem3d(text)` → `Chem3dRecord` | `parse_chem3d(text)` → dict | `parse_chem3d_json(text)` |
| `write_chem3d(&record)` | `write_chem3d(record)` | `write_chem3d_from_json(json)` |

## What is read

- The atom count on the first line (text after it is kept verbatim).
- Per atom: symbol, serial, position (Å), atom type number and neighbor
  serials. As in Open Babel, the first number after the coordinates is the
  type and the rest are neighbors; a line may end after the coordinates
  (no type). A neighbor serial of 0 means none and is dropped.

Fields are split by whitespace, so tab-separated and CRLF files from other
programs read too. Serials must be unique and positive and neighbors must
be atoms of the file; anything else, or text after the atoms, is refused
with the line number.

`chem3d_symbol_element` gives the element of a symbol: its leading letters
in exact case (`C`, `Cu`, `C12` → C). `Chem3dRecord::bonds` lists the bonds
from the neighbor lists. The JSON adds `atomic_numbers` and `bonds`
(0-based pairs). The format has no bond orders.

## Writer

The writer uses Open Babel's columns, so its files rewrite byte for byte.
A value too wide for its column gets more digits after one separating
space and reads back unchanged.

## Checked against Open Babel

`scripts/validation/chem3d_files.py` reads 26 files from 4 GitHub
repositories (Open Babel conversions, Materials Project cells and
fullerenes written by other programs) plus 20 files Open Babel wrote. The
record is
[chem3d-files-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/chem3d-files-2026-12-01.md):
all 46 read and rewrite to the same record, 30 byte for byte. Open Babel
3.1.0 reads the same positions, bonds and elements from 45 and reads
chematic's output the same way; it does not finish the 720-atom fullerene
within 60 s.
