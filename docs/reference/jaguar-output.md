# Jaguar output

`chematic_mol::jaguar` reads Schrödinger Jaguar logs, Open Babel's `jout`
format (read-only). Open Babel returns one geometry; chematic returns every
geometry table with its energy.

| Rust | Python | WASM |
|---|---|---|
| `parse_jaguar_output(text)` → `JaguarOutput` | `parse_jaguar_output(text)` → dict | `parse_jaguar_output_json(text)` |

## What is read

- The version from the `Jaguar version` banner.
- Frames: one per `Input geometry:`, `Symmetrized geometry:`, `new
  geometry:` (optimization step) and `final geometry:` table, marked with
  which it is. Labels are kept (`C1`, `Cl12`); the element is the label's
  leading letters. Each frame has the first `SCFE: SCF energy:` printed
  after it.
- Every `SCFE: SCF energy:` line with its method (`HF`, `DFT(b3lyp)`,
  `UHF`, …) and every `Total LMP2 Energy`, in Hartree.
- `net molecular charge`, `multiplicity`, `Geometry optimization
  complete`, and whether `Total elapsed time` was printed (end of run).

Coordinates are Å, as printed. The format has no bonds, and none are
invented. There is no writer. Malformed coordinate rows, unknown labels
and invalid energies are refused with the line number.

## Checked against cclib and Open Babel

`scripts/validation/jaguar_outputs.py` reads cclib's 30 Jaguar test logs.
The record is
[jaguar-outputs-2026-12-01](https://github.com/kent-tokyo/chematic/blob/main/validation/jaguar-outputs-2026-12-01.md):
all 30 read; on the 27 cclib 1.8.1 can read, atoms, charge, multiplicity,
coordinates, SCF and LMP2 energies equal cclib. Open Babel 3.1.0 returns
the unsymmetrized input geometry of single points.

Not covered: orbitals, populations, vibrational modes and excited states.
