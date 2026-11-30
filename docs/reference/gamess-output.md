# GAMESS / Firefly output

`chematic_mol::gamess` reads GAMESS (US) and Firefly logs, Open Babel's
`gamout` format (read-only). Open Babel returns one geometry; chematic
returns every geometry with its energy.

| Rust | Python | WASM |
|---|---|---|
| `parse_gamess_output(text)` → `GamessOutput` | `parse_gamess_output(text)` → dict | `parse_gamess_output_json(text)` |

## What is read

- The program (`GAMESS` or `Firefly`) and version from the banner.
- The input table `ATOM ATOMIC COORDINATES (BOHR)`: atom labels, elements
  from the nuclear charge column, positions (converted with GAMESS's
  0.52917724924 Å).
- `CHARGE OF MOLECULE` and the multiplicity line after it.
- Frames: the input geometry, one per `COORDINATES OF ALL ATOMS ARE (ANGS)`
  block of a geometry search, and the block after
  `EQUILIBRIUM GEOMETRY LOCATED` marked `equilibrium`. Each frame has the
  last `FINAL … ENERGY IS` value printed for it.
- Every `FINAL … ENERGY IS` line (Hartree) with its method label, and
  whether the run `TERMINATED NORMALLY`.

The format has no bonds, and none are invented. There is no writer.
Malformed coordinate rows, nuclear charges that are not elements or that
differ from the input table, and invalid energies are refused with the
line number.

## Checked against cclib and Open Babel

`scripts/validation/gamess_outputs.py` reads cclib's 37 GAMESS and Firefly
test logs. The record is
[gamess-outputs-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/gamess-outputs-2026-11-30.md):
atoms, charge, multiplicity, coordinates and SCF energies equal cclib 1.8.1
on 37/37 files, and the last geometry equals Open Babel's on 37/37.

Not covered: orbitals, populations, vibrational modes, excited states and
correlated (MP2, CC) energies.
