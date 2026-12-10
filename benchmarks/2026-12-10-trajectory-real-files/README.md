# Real simulation trajectories: chematic vs MDAnalysis and mdtraj

Protocol: [PROTOCOL.md](PROTOCOL.md) (committed before any of these files was
read by chematic). Result: [result.json](result.json). Script:
[`trajectory_realfile_parity.py`](../../scripts/validation/trajectory_realfile_parity.py).

Host: Linux x86-64 cloud container, CPython 3.13, chematic wheel built from
this branch (1.3.4 + trajectory streaming), MDAnalysis 2.11.0,
MDAnalysisTests 2.11.0, mdtraj 1.11.2.

## Outcome

**Partial pass.** Rules 2 and 3 hold. Rule 1 holds for 18 of 20 files with
the default DCD cell convention (`cosines`); the other 2 DCDs are refused by
default and agree with MDAnalysis once the convention is named.

| File | Format | Frames | chematic (default) | MDAnalysis | mdtraj | Max position diff (Å) |
|---|---|---:|---|---|---|---:|
| adk_oplsaa.xtc | XTC | 10 | read | equal | equal | 1.4e-05 |
| cobrotoxin.xtc | XTC | 3 | read | equal | equal | 6.7e-06 |
| YiiP_lipids.xtc | XTC | 5 | read | equal | equal | 1.4e-05 |
| aux_edr.xtc | XTC | 4 | read | equal | equal | 9.2e-06 |
| xyz_random_walk.xtc | XTC | 100 | read | equal | equal | 4.6e-06 |
| xtc_test_only_10_frame_10_atoms.xtc | XTC | 10 | read | equal | equal | 7.6e-06 |
| test.xtc | XTC | 5 | read | equal | equal | 7.6e-06 |
| adk_oplsaa.trr | TRR | 10 | read | equal | equal | 3.8e-06 |
| cobrotoxin.trr | TRR | 3 | read | equal | equal | 1.9e-06 |
| trr_test_only_10_frame_10_atoms.trr | TRR | 10 | read | equal | equal | 0.0e+00 |
| surface.trr | TRR | 1 | read | equal | equal | 4.8e-07 |
| test.trr | TRR | 5 | read | equal | equal | 7.6e-06 |
| adk_dims.dcd | DCD | 98 | read | equal | equal | 0.0e+00 |
| adk_dims2.dcd | DCD | 102 | read | equal | equal | 0.0e+00 |
| adk_gbis_tmd-fast1_NAMD.dcd | DCD | 100 | read | equal | equal | 0.0e+00 |
| SiN_tric_namd.dcd | DCD | 1 | read | equal | equal | 0.0e+00 |
| tip125_tric_C36.dcd | DCD | 10 | refused (cell convention) | – | – | 0.0e+00 |
| ifabp_apo_100mM.dcd | DCD | 5 | read | equal | equal | 0.0e+00 |
| watdyn.dcd | DCD | 10 | read | equal | equal | 0.0e+00 |
| test.dcd | DCD | 5 | refused (cell convention) | – | – | 0.0e+00 |

- Velocities and forces (TRR) agree within 1.9e-6 Å/ps and 1.8e-5
  kJ/(mol Å); cells within 7.5e-6 Å and 3.4e-6°; times and steps exactly.
- Indexed reads (`reader[i]`, 200 random frames or all) equal sequential
  reads bit for bit on every file read.
- `empty.dcd` (0 bytes): refused by all three.

**The 2 refusals.** chematic does not guess the DCD cell convention by
default; both files are read with an explicit `dcd_cell_angles`:

- `tip125_tric_C36.dcd` stores CHARMM c36's symmetric box matrix.
  `dcd_cell_angles="charmm-matrix"` (or `"auto"`) gives MDAnalysis' cell
  on every frame. mdtraj reads the six numbers as lengths and angles
  (angles of −2.6°, 9.6°, 14.6°), so chematic and mdtraj differ there.
- `test.dcd` stores angles in degrees. `"degrees"` (or `"auto"`) agrees
  with both libraries.

`"auto"` is the VMD / MDAnalysis per-frame guess. It is not the default
because a box matrix with only positive entries reads as degrees without
any error.

## Defects the run found, fixed before this result

The first run (same protocol, earlier build) refused 4 of 8 DCDs:

| File | Cause | Fix |
|---|---|---|
| adk_dims.dcd | header declares 500 frames, file holds 98 | frames are read until the data end at a frame boundary (VMD, MDAnalysis, mdtraj); a frame cut short before the declared count is still truncation; whole frames after it are read |
| test.dcd | title record length (164) disagrees with NTITLE (3 lines) | lines are read by NTITLE when both length markers agree |
| adk_dims2.dcd | unit cell of six zeros | six zeros = no cell |
| tip125_tric_C36.dcd | CHARMM box matrix | new `DcdCellConvention::CharmmShapeMatrix` and `Auto` |

The harness was also corrected between runs: mdtraj's public
`TRRTrajectoryFile.read()` has no velocity/force flags, so the TRR rows
now use its `_read(..., get_velocities, get_forces)` as stored by the file,
and peak RSS is reset after imports (`/proc/self/clear_refs`), since the
import peak hid the reading cost.

## Files over 256 MiB

Built from real frames only (see protocol). One process per reader;
sequential pass, plus 200 random `reader[i]` for chematic; warm page cache,
single run.

| File | Frames | chematic | MDAnalysis | mdtraj |
|---|---:|---|---|---|
| big.xtc (257 MiB) | 1630 | 1.91 s, +6.4 MiB | 2.09 s, +4.0 MiB | 1.93 s, +2.5 MiB |
| big.trr (262 MiB) | 240 | 0.91 s, +9.2 MiB | 1.47 s, +5.0 MiB | 1.36 s, +4.6 MiB |
| big.dcd (259 MiB) | 6762 | 0.15 s, +2.2 MiB | 0.26 s, +0.5 MiB | 0.11 s, +0.2 MiB |

Every frame of each big file agrees with both libraries. chematic's peak RSS
grows by at most 9.2 MiB (limit 100 MiB); the whole-buffer
`read_trajectory` refuses these files (256 MiB limit).

## XTC decoding speed

The evaluator measured chematic 1.15 s vs mdtraj 0.88 s for a sequential
read of a 105 MB synthetic XTC. The bit reader now loads an 8- or 16-byte
window instead of reading bit by bit, and packed integers use 32/64-bit
arithmetic when they fit (output unchanged; same checksums, same tests).
Rust `trajectory_scale_bench read`, same host, warm cache:

| File | Before | After |
|---|---:|---:|
| synthetic 400 × 50,000 atoms (105 MB) | 1.22-1.46 s | 0.28-0.30 s |
| adk_oplsaa.xtc × 163 (269 MB, 1,630 × 47,681 atoms) | 1.51-2.02 s | 1.38-1.53 s |

From Python (frames as numpy arrays), the 105 MB synthetic file reads in
0.52 s vs mdtraj 0.68 s and MDAnalysis 0.69 s; on the real 269 MB file the
three are within 10% (table above). Real GROMACS output has many short
run-length groups, where the remaining cost is integer division.

## Supported scope

- `TrajectoryReader(path)` (Python), `TrajectoryChunkReader` /
  `read_trajectory_frame` (WASM) and `chematic_trajectory::stream` (Rust)
  have no byte limit; memory holds one frame plus one offset per frame
  (indexed) or about twice the frame being completed (chunked).
- XTC/TRR concatenations are one trajectory. DCD frame counts follow the
  data. A DCD whose cell convention is not cosines needs
  `dcd_cell_angles`.
