# ADF output

`chematic_mol::adf` reads Amsterdam Density Functional outputs, Open
Babel's `adfout` format (read-only).

| Rust | Python | WASM |
|---|---|---|
| `parse_adf_output(text)` → `AdfOutput` | `parse_adf_output(text)` → dict | `parse_adf_output_json(text)` |

## What is read

- The version from the `Amsterdam Density Functional (ADF)` banner.
- The `ATOMS` table: labels (`C`, `C.dz`; the element is the part before
  `.`), nuclear charges and positions. The fragment (atom) runs that open
  an ADF output come before it and are not the molecule's.
- One frame per `Coordinates (Cartesian)` table of a geometry
  optimization (Å columns), the one after `Final Geometry` marked `final`.
- Every `Total Bonding Energy:` (Hartree; the indented repeat in the
  energy summary is skipped) and each optimization step's energy (`new :`
  in 2007, `current energy` in 2013).
- Charge and multiplicity from the last `Net Charge:` line and the `Spin
  polar:` line after it (multiplicity = |spin polarization| + 1, 1 without
  one), `Geometry CONVERGED`, and whether `NORMAL TERMINATION` was printed
  after the `ATOMS` table.

Coordinates are Å, as printed. The format has no bonds, and none are
invented. There is no writer. Malformed rows, unknown labels, atoms that
differ from the `ATOMS` table and invalid energies are refused with the
line number.

## Checked against cclib and Open Babel

`scripts/validation/adf_outputs.py` reads cclib's 22 ADF test outputs. The
record is
[adf-outputs-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/adf-outputs-2026-12-01.md):
all 22 read; on the 20 cclib 1.8.1 can read, atoms, charge, multiplicity,
coordinates and energies equal cclib. Open Babel 3.1.0 reads only the 4
geometry optimizations and nothing from the 18 other files.

Not covered: orbitals, fragments, populations, vibrational modes and
excitations.
