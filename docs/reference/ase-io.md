# ASE-style reading and writing

`chematic.ase_io` reads and writes atomic structures as numpy arrays, with
`read`, `iread` and `write` calls that follow `ase.io`. ASE does not need to be
installed; it is only used by `Frame.to_ase()` and `Frame.from_ase()`.

```python
from chematic import ase_io

last = ase_io.read("md.extxyz")              # the last frame
frames = ase_io.read("md.traj", index=":")   # a list
for frame in ase_io.iread("md.extxyz", "::10"):
    print(frame.positions.shape, frame.results.get("energy"))

ase_io.write("out.traj", frames)
atoms = last.to_ase()                        # requires ASE
```

## Formats

| Format | File names | Read | Write |
|---|---|---|---|
| `extxyz` | `.extxyz`, `.xyz` | yes | yes, with `append=True` |
| `traj` (ASE binary trajectory) | `.traj` | yes | yes |
| `vasp` (POSCAR) | `POSCAR*`, `CONTCAR*`, `.vasp`, `.poscar` | yes | one frame |

Pass `format=` for other file names.

## What a `Frame` holds

| Attribute | Contents |
|---|---|
| `numbers`, `positions` | atomic numbers and Å coordinates |
| `cell`, `pbc` | 3×3 cell (zeros if none) and periodicity |
| `arrays` | other per-atom values, such as `tags` |
| `info` | frame-level values |
| `results` | `energy`, `forces`, `stress` and other calculator results |
| `constraints` | `.traj` constraint records as dicts |

A writer raises `ValueError` when its format cannot hold something in the frame
(for example constraints in extxyz), so data is not dropped on output. POSCAR
selective dynamics and velocities are not read. An extxyz file is read up to
its first invalid frame, which raises `ValueError`.
