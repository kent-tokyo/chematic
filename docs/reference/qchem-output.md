# Q-Chem output

`chematic_mol::qchem_output` reads Q-Chem logs, Open Babel's `qcout` format
(read-only). Open Babel returns one geometry; chematic returns every frame
with its energy.

| Rust | Python | WASM |
|---|---|---|
| `parse_qchem_output(text)` → `QchemOutput` | `parse_qchem_output(text)` → dict | `parse_qchem_output_json(text)` |

## What is read

- One frame per `Standard Nuclear Orientation` block (`Angstroms` or
  `Bohr`), with element symbols as printed and the last
  `Total energy in the final basis set` (Hartree) printed for it.
- Every such SCF energy, the optimization's `Final energy is`, and whether
  `OPTIMIZATION CONVERGED` was printed.
- Charge and multiplicity from the first `$molecule` section of the echoed
  input (none when it says `read`), the version from the banner, and
  whether the run ended normally.

The format has no bonds, and none are invented. There is no writer.
Malformed rows, unknown element symbols, unknown units and invalid energies
are refused with the line number.

## Checked against cclib and Open Babel

`scripts/validation/qchem_outputs.py` reads cclib's 55 Q-Chem test logs.
The record is
[qchem-outputs-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/qchem-outputs-2026-11-30.md):
atoms, charge, multiplicity, all 231 frames and all SCF energies equal
cclib 1.8.1, and the last geometry equals Open Babel's on 55/55.

Not covered: orbitals, populations, vibrational modes, excited states and
correlated energies.
