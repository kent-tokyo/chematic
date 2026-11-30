# CASTEP .castep output

`chematic_mol::castep` reads CASTEP's main output file, Open Babel's
`castep` format (read-only). Open Babel returns one structure; chematic
returns every run and every ionic step with its results.

| Rust | Python | WASM |
|---|---|---|
| `parse_castep_output(text)` → `CastepOutput` | `parse_castep_output(text)` → dict | `parse_castep_output_json(text)` |

## What is read

Each run (starting at the `Welcome to … CASTEP version …` banner; a file
may hold appended runs) is a `CastepRun` with its version and whether
`Finalisation time` was printed. Its frames are split where CASTEP prints
`BFGS: starting iteration`, `BFGS: improving iteration` (also `LBFGS:`) or
`Starting MD iteration`, as ASE splits them. Each frame has:

- the cell from the last `Real Lattice(A)` block and the species and
  fractional coordinates from the last `Cell Contents` table, with Cartesian
  positions in Å; a step that does not reprint them keeps the previous ones;
- species labels as printed (`Si`, custom `Si:1`) and their elements;
- the last value of each energy line (`Final energy, E`,
  `Final free energy (E-TS)`, `NB est. 0K energy (E-0.5TS)`,
  `Total energy corrected for finite basis set` and the
  dispersion-corrected lines), eV, under its printed label;
- every force table (`Forces`, `Constrained Forces`, `Symmetrised Forces`,
  …) with its title, eV/Å, and which components were printed `(cons'd)`;
- the stress tensor and pressure, GPa.

The format has no bonds, and none are invented. There is no writer.
Malformed tables, species with no element, a changing ion count and a step
before any structure are refused with the line number.

## Checked against ASE and Open Babel

`scripts/validation/castep_outputs.py` reads 13 real `.castep` files
(CASTEP 17.2–23.1). The record is
[castep-outputs-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/castep-outputs-2026-11-30.md):
every frame's elements, positions, cell, forces, stress and energies equal
ASE 3.30's. Open Babel returns the starting structure instead of the last
one in 5 of the 6 files where atoms move.

Not covered: `.cell`/`.param` input files, Mulliken and Hirshfeld analysis,
band energies, and the binary `.check` file.
