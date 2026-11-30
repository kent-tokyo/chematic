# SHELX .ins / .res files

`chematic_mol::shelx` reads SHELX instruction files (`.ins`, `.res`), which
Open Babel also reads (read-only). Every physical line is kept, so
`write_shelx` returns the file byte for byte (line endings normalized to
`\n`).

| Rust | Python | WASM |
|---|---|---|
| `parse_shelx(text)` → `ShelxDocument` | `parse_shelx(text)` → dict | `parse_shelx_json(text)` |
| `ShelxDocument::geometry()` | `shelx_geometry(text)` → dict | `shelx_geometry_json(text)` |
| `write_shelx(&doc)` | — | — |

## What is interpreted

- `TITL`, `CELL` (wavelength, a b c α β γ), `ZERR`, `LATT`, `SYMM` (as
  written), `SFAC` in the short (`SFAC C H N O`) and long (one element plus
  scattering factors) form, `FVAR`.
- Atoms: name, `SFAC` number, coded x y z and occupancy, one U(iso) or six
  U(ij), the `PART` and `AFIX` in force, and the line the atom starts on.
  `=` continuation lines are joined and `!` comments removed.
- `Q` peaks of a `.res` file are kept in `q_peaks`, not with atoms.
- Reading stops at `END`. A line that starts with a blank and does not
  continue an `=` line is a comment, as in SHELXL.

`geometry()` decodes SHELX's codes for coordinates and occupancies: `10 + p`
is a fixed `p`, `10·m + p` is `p · fv(m)` and `−(10·m + p)` is
`p · (fv(m) − 1)`. It converts fractional coordinates to Cartesian Å with a
along x and b in the xy plane. Symmetry operators are returned as written and
not applied, so the result is the asymmetric unit. The format has no bonds,
and none are invented.

Malformed `CELL`, `LATT` or atom cards, unknown `SFAC` elements, `SFAC`
numbers out of range and free variables missing from `FVAR` are refused
with the line number.

## Checked against ASE and Open Babel

`scripts/validation/shelx_files.py` writes seven crystals in AIRSS/ASE style
and SHELXL style and compares chematic with ASE and Open Babel 3.1.0. The
record is
[shelx-files-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/shelx-files-2026-11-30.md):
14/14 read and written back byte for byte, 7/7 equal to ASE. Open Babel
reads none of the AIRSS-style files, drops the atom after each `=`
continuation, and reads the `Q` peak after `END` as a `*` atom.

Not covered: `RESI`/`FRAG` residues, `HFIX` hydrogen generation, applying
`SYMM`/`LATT` to build the full cell, and a structured writer (edit the
lines and write them back).
