# CSSR

`chematic_mol::cssr` reads and writes Cambridge Structure Search and
Retrieval (CSSR) files, Open Babel's `cssr` format (Open Babel 3.1 only
writes it). Zeo++, RASPA, pymatgen and many MOF and zeolite data sets use
it.

| Rust | Python | WASM |
|---|---|---|
| `parse_cssr(text)` → `CssrRecord` | `parse_cssr(text)` → dict | `parse_cssr_json(text)` |
| `write_cssr(&record)` | `write_cssr(record)` | `write_cssr_from_json(json)` |

## What is read

- Cell lengths (Å) and angles (degrees), and the space-group text after
  `SPGR =`, from the two header lines.
- The atom count, the coordinate flag (0 fractional, 1 Cartesian) and two
  title lines.
- Per atom: serial, label (`O1`, `Si12`, `Mof_H`), position, up to eight
  neighbor serials (0 = none) and the charge when present. Later fields
  are ignored. Rows Open Babel writes with the serial glued to the label
  (`  1Cl1`) are split.

Fields are read by whitespace, not by column, so files whose numbers
overrun the CCDC columns read too. Neighbors must name atoms of the file
and serials must be unique and positive; anything else is refused with
the line number.

`cssr_label_element` gives the element of a label: its leading letters
when they are an element symbol in exact case (`Si12` → Si, `OW` → none).
The JSON adds `atomic_numbers` and `cartesian_positions` (Å, a along x, b
in the xy plane).

## Writer

The writer uses the CCDC column layout. A value too wide for its column
is written with more digits after one separating space, so every record
reads back unchanged.

## Checked against chemfiles and Open Babel

`scripts/validation/cssr_files.py` reads 121 CSSR files from 44 GitHub
repositories. The record is
[cssr-files-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/cssr-files-2026-12-01.md):
120 read (a fuzzing file with serial 0 is refused), all 120 rewrite to the
same record; on the 67 chemfiles 0.10.4 reads, cell, names, positions and
bonds equal chemfiles. Ten molecules written to CSSR by Open Babel read
back equal to the SDF they came from.
