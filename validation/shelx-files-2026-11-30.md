# SHELX .ins/.res vs ASE and Open Babel — 2026-11-30

```sh
cargo build --release -p chematic-mol --example shelx_probe
python3 scripts/validation/shelx_files.py --cache /tmp/shelx --obabel obabel
```

Corpus: 7 crystals (NaCl, Si, Cu, MgO, ZnO wurtzite, rutile, a P2₁/c
four-atom basis expanded to 16 atoms) written twice: by ASE 3.30.0's `res`
writer (AIRSS style: `TITL` then blank-indented comment lines, `SFAC` in the
long form), and in SHELXL style (`ZERR`, `UNIT`, `L.S.`, `FVAR` with a
free-variable occupancy `21.0`, U(ij) split over an `=` continuation line,
`PART`/`AFIX`, `!` comments, `HKLF`/`END` and a `Q1` peak after `END`).

| Check | Result |
|---|---|
| Read | 14 / 14 |
| Written back byte for byte | 14 / 14 |
| Atomic numbers and Cartesian positions equal to ASE (1e-6 Å; AIRSS-style files) | 7 / 7 |
| Open Babel 3.1.0 (`obabel -ires`) returns a molecule | 7 / 14 |
| Open Babel real atoms equal (1e-4 Å) | 2 / 7 |

Open Babel differences, all Open Babel defects:

- AIRSS / ASE-style files (7): Open Babel returns no molecule. These files
  put blank-indented comment lines after `TITL`, which SHELXL ignores.
- `=` continuation (5 of 7 SHELXL-style files): Open Babel drops the atom
  that follows a continued atom line (MgO 5 of 8 atoms, Si 5 of 8, ZnO 3 of
  4, rutile 4 of 6, monoclinic 9 of 16).
- Data after `END` (6 of 7): Open Babel adds the `Q1` peak as a `*` dummy
  atom. chematic stops at `END` and keeps `Q` peaks apart from atoms.

chematic agrees with ASE on every file ASE reads, and on the SHELXL-style
files it returns every atom with the occupancy `21.0` decoded through
`FVAR` (0.7).
