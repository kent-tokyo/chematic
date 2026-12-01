# Biosym / Materials Studio CAR

`chematic_mol::biosym_car` reads and writes Biosym archive (`.car`) files
from Materials Studio, Insight II and Discover, Open Babel's `car` format
(Open Babel 3.1 only reads it). LAMMPS `msi2lmp` reads these files.

| Rust | Python | WASM |
|---|---|---|
| `parse_biosym_car(text)` → `BiosymCarRecord` | `parse_biosym_car(text)` → dict | `parse_biosym_car_json(text)` |
| `write_biosym_car(&record)` | `write_biosym_car(record)` | `write_biosym_car_from_json(json)` |

## What is read

- The header: `!BIOSYM archive` version, `PBC=ON|OFF|2D`, the title and
  the optional `!DATE` line.
- The `PBC a b c alpha beta gamma (group)` cell line when `PBC=` is not
  `OFF`.
- The atoms of each molecule (`end` closes a molecule, a second `end` the
  file): name, Cartesian position (Å), residue name and number,
  force-field potential type, element column and partial charge.

Atom lines are split by whitespace, so the 1997 Discover layout, the
Materials Studio layout and CRLF files read. Missing `end` lines at the
end of the file are accepted; text after the final `end` (a second frame
of an `.arc` trajectory) is refused with the line number.

`biosym_car_element` gives the element of the element column, ignoring case
(`AL` → Al); `Xx` has none. The JSON adds `atomic_numbers`, one list per
molecule.

## Writer

The writer uses the Materials Studio columns, so Materials Studio files
rewrite byte for byte, with more digits where a value needs them to read
back unchanged.

## Checked against Open Babel

`scripts/validation/biosym_car_files.py` reads 110 CAR files from 51
GitHub repositories. The record is
[biosym-car-files-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/biosym-car-files-2026-12-01.md):
all 110 read and rewrite to the same record, 37 byte for byte. Open Babel
3.1.0 reads the same molecules, positions, elements and cells from the 108
it finishes within 120 s and reads chematic's output the same way; it
gives no element for the upper-case `AL` column.
