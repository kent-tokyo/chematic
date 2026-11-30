# CASTEP .castep outputs vs ASE and Open Babel — 2026-11-30

```sh
cargo build --release -p chematic-mol --example castep_probe
python3 scripts/validation/castep_outputs.py --cache /tmp/castep --obabel obabel
```

Corpus: the 12 `.castep` files of aiida-castep's test data (GitLab
`bz1/aiida-castep`, commit `523a5b46309eea95191fedb5c37124dd00a6477f`:
H₂ and O₂ geometry optimizations, a spin-polarized run, Si with cell
relaxation and stress, N₂ MD, single points, a band structure and a file with
two appended runs; CASTEP 17.2, 19.1 and 20.11) and ASE 3.30.0's
`test/testdata/castep/md.castep` (Si MD, CASTEP 23.1). Comparators: ASE
3.30.0 `read(format="castep-castep", index=":")`, which reads only the last
run of a file, and Open Babel 3.1.0 `obabel -icastep`.

| Check | Result |
|---|---|
| Read | 13 / 13 (14 runs, 145 frames) |
| Same number of frames as ASE (last run) | 13 / 13 |
| Elements, positions and cell equal to ASE (1e-6 Å) | 144 / 144 |
| Last force block equal (1e-9 eV/Å) | 54 / 54 |
| Stress equal (1e-9 GPa) | 92 / 92 |
| ASE `energy` and `free_energy` among the frame's energy lines (1e-9 eV) | 144 / 144 each |
| Open Babel returns a structure | 13 / 13 |
| Open Babel structure equals the last frame (interatomic distances, 1e-4 Å) | 8 / 13 |

Open Babel rebuilds the cell from a, b, c, α, β, γ, so its Cartesian
coordinates of non-orthogonal cells are rotated; the comparison therefore
uses interatomic distances.

Open Babel returns the **starting** structure, not the last one, in 5 of the
6 files where atoms move (H₂ and O₂ optimizations, N₂ MD, Si MD): for the H₂
optimization it reports the 1.5 Å input bond, not the optimized 0.75 Å.
chematic returns every frame.

ASE does not read the `Pressure:` line (it expects it directly after the
stress rows, but CASTEP prints an empty `*   *` line first); chematic reads
it.
