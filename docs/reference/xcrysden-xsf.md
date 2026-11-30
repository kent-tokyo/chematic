# XCrySDen XSF and AXSF

`chematic_mol::xsf` reads and writes XCrySDen structure files: static `.xsf`
and animated `.axsf`. Open Babel reads these only.

| Rust | Python | WASM / Node |
|---|---|---|
| `parse_xsf(text)` → `XsfRecord` | `parse_xsf(text)` → dict | `parse_xsf_json(text)` |
| `write_xsf(&record)` | `write_xsf(record)` | `write_xsf_from_json(json)` |
| `record.frame_geometry(i)` | `xsf_frame_geometry(record, i)` | `xsf_frame_geometry_json(text, i)` |

## What is kept

- Periodicity keyword (`MOLECULE`, `POLYMER`, `SLAB`, `CRYSTAL`), or none for
  a bare `ATOMS` molecule, and `ANIMSTEPS`.
- `PRIMVEC` and `CONVVEC`, shared by all frames or given per animation step
  (`PRIMVEC 3`).
- One frame per `PRIMCOORD` or `ATOMS` section, with its step number. Each
  atom keeps its species token as written (atomic number or symbol), its
  position and, when present, its force.
- `BEGIN_INFO` and `BEGIN_BLOCK_DATAGRID_2D/3D` blocks, verbatim and in
  order. They are not interpreted.
- `#` comment text. Its position in the file is not kept.

Numbers stay source decimal strings and are checked finite. Positions and
cells are Å; forces are as written (XCrySDen uses Hartree/Å). Writing a
record and reading it back gives the same record; the layout is canonical,
not the source's. The format has no bonds, and none are invented.

## Refusals

Unknown keywords, malformed or non-finite numbers, a `PRIMCOORD` with fewer
atoms than its count, atom lines with other than 3 or 6 numbers, unknown
species, per-step cells without a matching frame, and unterminated blocks are
refused with their line number. `XsfLimits` caps input bytes, atoms and
frames. JSON records refuse unknown and duplicate keys.

## Checked against ASE and Open Babel

`scripts/validation/xsf_files.py` writes crystals, a slab, a nanotube,
molecules and AXSF animations with forces through ASE, adds public XSF files
from GitHub, and compares every frame with ASE's reader. Record:
[xsf-files-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/xsf-files-2026-11-30.md).
