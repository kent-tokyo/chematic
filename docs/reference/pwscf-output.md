# Quantum ESPRESSO pw.x output

`chematic_mol::pwscf` reads the output of Quantum ESPRESSO's `pw.x`, Open
Babel's `pwscf` format (read-only). Open Babel returns the last geometry;
chematic returns every configuration of every run with its results.

| Rust | Python | WASM |
|---|---|---|
| `parse_pwscf_output(text)` → `PwscfOutput` | `parse_pwscf_output(text)` → dict | `parse_pwscf_output_json(text)` |

## What is read

Each `Program PWSCF` run becomes a `PwscfRun` with the version, `celldm(1)`
(bohr), `Final energy` / `Final enthalpy` (Ry) and whether `JOB DONE.` was
printed. Its frames, in order:

- `header`: the input structure from `crystal axes` and
  `positions (alat units)`;
- `step`: each `ATOMIC_POSITIONS` card of a relax, vc-relax or md run, with
  the `CELL_PARAMETERS` card printed before it (`alat=`, `bohr`,
  `angstrom`); positions in `alat`, `bohr`, `angstrom` or `crystal` units;
- `final`: the card between `Begin final coordinates` and
  `End final coordinates`.

Each frame has its atom labels as printed (`Fe1`) with their element,
Cartesian positions and cell in Å (QE's Bohr radius, 0.529177210903 Å), and
the results printed after it and before the next frame: the last `!`/`!!`
total energy (Ry), forces (Ry/bohr) and total stress (Ry/bohr³). The format
has no bonds, and none are invented. There is no writer.

Malformed numbers in these blocks, labels with no element, missing units,
`ATOMIC_POSITIONS (crystal_sg)` and a run that stops before listing its
atoms are refused with the line number.

## Checked against ASE and Open Babel

`scripts/validation/pwscf_outputs.py` reads all 282 `pw.x` benchmark outputs
of the Quantum ESPRESSO test suite. The record is
[pwscf-outputs-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/pwscf-outputs-2026-11-30.md):
282/282 read; on the 273 files ASE reads, every configuration's elements,
positions, cell, forces and stress equal ASE's. Energies differ only in
hybrid-functional runs, where ASE takes the first of several total energies
and chematic the converged last one. Open Babel returns a molecule for 38
files and, of those, misplaces every `bohr` geometry by a factor of 1.89.

Not covered: band energies, magnetic moments, Fermi energy, k points, and
other programs of the suite (`cp.x`, `ph.x`).
