# Alchemy

`chematic_mol::alchemy` reads and writes Alchemy molecule files, Open
Babel's `alc` format (RasMol and RasTop ship examples in it).

| Rust | Python | WASM |
|---|---|---|
| `parse_alchemy(text)` → `AlchemyRecord` | `parse_alchemy(text)` → dict | `parse_alchemy_json(text)` |
| `write_alchemy(&record)` | `write_alchemy(record)` | `write_alchemy_from_json(json)` |

## What is read

- The `n ATOMS, m BONDS, k CHARGES` header; text after `CHARGES` is kept
  verbatim.
- Per atom: serial, Alchemy type (`C3`, `CAR`, `NPL3`, `O2`, `CL`, `Si`, …),
  position (Å) and charge.
- Per bond: serial, the two atoms and the kind (`SINGLE`, `DOUBLE`,
  `TRIPLE`, `AROMATIC`).

Bonds must join two different atoms of the file and atom serials must be
unique; anything else, including unknown bond kinds, is refused with the
line number.

`alchemy_type_element` gives the element of a type: the type itself when it
is a symbol (`Si`, `CL`, `BR`), else its first letter when a hybridization
suffix follows (`C3`, `CAR`, `NPL3`, `N3+`). `DU` and `LP` have none. The
JSON adds `atomic_numbers` (null where the type names no element).

## Writer

The writer uses Open Babel's columns, so files Open Babel wrote rewrite
byte for byte. Values that need more digits get them after one separating
space and read back unchanged.

## Checked against Open Babel

`scripts/validation/alchemy_files.py` reads 15 Alchemy files from 10
GitHub repositories plus 10 molecules Open Babel wrote. The record is
[alchemy-files-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/alchemy-files-2026-12-01.md):
24 of 25 read (one file with `f` placeholders for numbers is refused), all
24 rewrite to the same record, 17 byte for byte. Open Babel 3.1.0 reads
the same positions, bonds and elements from all 24 and reads chematic's
output the same way; it gives no element for the `CAR` type of the 7
RasMol aspirin files.
