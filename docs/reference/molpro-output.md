# Molpro output

`chematic_mol::molpro` reads Molpro outputs, Open Babel's `mpo` format
(read-only). Open Babel returns one geometry; chematic returns every
geometry with the energies printed.

| Rust | Python | WASM |
|---|---|---|
| `parse_molpro_output(text)` → `MolproOutput` | `parse_molpro_output(text)` → dict | `parse_molpro_output_json(text)` |

## What is read

- The version from the `Version` banner line (`2012.1`).
- Frames: one per `ATOMIC COORDINATES` table (bohr, converted with the
  CODATA 2018 0.529177210903 Å; with the nuclear charge column) and per
  `Current geometry (xyz format, in Angstrom)` block of an optimization,
  with the `ENERGY=` of its comment. The element is the label's leading
  letters, any case (`C1`, `CL`).
- Every `!<method> STATE <n> Energy` and `!<method> total energy` line
  (Hartree): RHF, UHF, RKS, MP2-MP4, CCD, CCSD, CCSD(T), ….
- Charge and multiplicity from the first `NUMBER OF ELECTRONS: a+ b-`
  line: charge = Σ nuclear charges − a − b, multiplicity = a − b + 1.
- `END OF GEOMETRY OPTIMIZATION`, and whether the run ended (`Variable
  memory released` or `Molpro calculation terminated`).

The format has no bonds, and none are invented. There is no writer.
Malformed coordinate rows, unknown labels, electron counts and invalid
energies are refused with the line number.

## Checked against cclib and Open Babel

`scripts/validation/molpro_outputs.py` reads cclib's 42 Molpro test files.
The record is
[molpro-outputs-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/molpro-outputs-2026-12-01.md):
all 42 read; on the 33 cclib 1.8.1 can read, atoms, charge, multiplicity,
coordinates and SCF energies equal cclib. Open Babel 3.1.0 gives the last
geometry on 40/42; on the 2012 and 2018 optimization outputs it returns the
starting geometry.

Not covered: orbitals, populations, vibrational modes and gradients.
