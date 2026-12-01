# NWChem output

`chematic_mol::nwchem_output` reads NWChem logs, Open Babel's `nwo` format
(read-only). Open Babel returns one geometry; chematic returns every
geometry table with its energy, and the energy-gradient tables.

| Rust | Python | WASM |
|---|---|---|
| `parse_nwchem_output(text)` → `NwchemOutput` | `parse_nwchem_output(text)` → dict | `parse_nwchem_output_json(text)` |

## What is read

- The version from the `Northwest Computational Chemistry Package` banner.
- Frames: one per `Geometry "<name>" -> "<name>"` table, with the tag, the
  nuclear charge column, positions (Å; `a.u.` tables converted with
  NWChem's 1.889725989 bohr/Å) and the optimization `Step N` it belongs
  to. Each frame has the first `Total SCF energy` / `Total DFT energy`
  printed after it; later ones in the same step are line-search points at
  other geometries.
- Elements come from the tag as NWChem reads it: the first two letters if
  they name an element (case-insensitive), else the first. `Bq…` (ghost)
  and `X…` (dummy) tags have no element.
- Every `Total SCF/DFT/MP2/SCS-MP2 energy` and `<method> total energy /
  hartree` (CCSD, CCSD(T), …) line, in Hartree.
- Every `<method> ENERGY GRADIENTS` table: positions (bohr converted to Å)
  and the gradient (Hartree/bohr). In a BOMD run these are the only
  per-step geometries.
- The first charge (`Charge :`, SCF `charge =`) and multiplicity (`Spin
  multiplicity:`, number or name; SCF: 2 × `open shells` + 1), `Optimization
  converged`, and whether `Total times` was printed (end of run).

The format has no bonds, and none are invented. There is no writer.
Malformed coordinate and gradient rows, unknown tags with a non-zero
nuclear charge, and invalid energies are refused with the line number.

## Checked against cclib and Open Babel

`scripts/validation/nwchem_outputs.py` reads cclib's 37 NWChem test logs.
The record is
[nwchem-outputs-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/nwchem-outputs-2026-11-30.md):
atoms, charge, multiplicity, coordinates (BOMD trajectories included), SCF
energies and gradients equal cclib 1.8.1 on 37/37 files. Open Babel 3.1.0
gives the last geometry on 31/37; on all six geometry optimizations it
prints atoms at the origin or unreadable numbers.

Not covered: orbitals, populations, vibrational modes, excited states and
property sections.
