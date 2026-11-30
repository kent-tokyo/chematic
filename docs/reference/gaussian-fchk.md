# Gaussian formatted checkpoint (fchk)

`chematic_mol::fchk` reads and writes Gaussian formatted checkpoint files
(`.fchk`, `.fch`, `.fck`; Q-Chem writes the same layout). Open Babel reads
this format only; chematic also writes it back.

| Rust | Python | WASM / Node |
|---|---|---|
| `parse_fchk(text)` → `FchkRecord` | `parse_fchk(text)` → dict | `parse_fchk_json(text)` |
| `write_fchk(&record)` | `write_fchk(record)` | `write_fchk_from_json(json)` |
| `record.geometry()` | `fchk_geometry(record)` → `(atomic_numbers, positions)` | `fchk_geometry_json(text)` |

## What is kept

Every section, in file order, with its name and type: integer, real,
character and logical scalars and arrays. Real numbers stay source decimal
strings (`"-7.500228212778517E+01"`), because a 16-digit scalar does not
always survive a binary64 reformat; accessors parse them on demand and refuse
non-finite or underflowed values. Character arrays keep their 12-column
chunks, padding included. The title and job lines are kept verbatim. A file
read and written again is byte-identical; CRLF input is written with LF.

Typed accessors: `charge`, `multiplicity`, `total_energy`,
`atomic_numbers`, `coordinates_bohr`, `real_array(name)` (for example
`Mulliken Charges`, `Dipole Moment`) and `geometry`, which converts bohr to
Ångström with `FCHK_BOHR_ANGSTROM` = 0.52917721092 (Gaussian 09/16, CODATA
2010). The format has no bonds, and none are invented; use a separate
perception step when connectivity is wanted.

## Refusals

Malformed headers, non-numeric values, arrays shorter or longer than their
`N=`, Hollerith (`H`) sections, and records the writer cannot lay out (names
over 40 columns, tokens wider than their field, character values over 12
columns) are refused with the line number. `geometry` refuses mismatched
lengths and ghost/dummy atomic numbers (≤ 0). `FchkLimits` caps input bytes,
array length and section count. JSON records refuse unknown and duplicate
keys.

## Checked on real files

`scripts/validation/fchk_real_files.py` runs the 74 `*.fchk` files in cclib's
test data (Gaussian 09/16, Q-Chem 5.2/5.4/6.0). Record:
[fchk-real-files-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/fchk-real-files-2026-11-30.md).
