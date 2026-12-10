# Real simulation trajectories: chematic vs MDAnalysis and mdtraj (preregistered)

Written 2026-12-10 before any of these files was read by chematic. Evaluator
1.3.4 next step 2: large-trajectory reading from Python beyond the 256 MiB
whole-buffer limit, checked against MDAnalysis and mdtraj on real
simulation output.

## Inputs (fixed)

Every XTC, TRR and DCD trajectory shipped in `MDAnalysisTests` 2.11.0
(`MDAnalysisTests.datafiles`), which chematic's tests and earlier records
have not used (chematic's own fixtures were written by MDAnalysis from
synthetic coordinates):

| Format | Files |
|---|---|
| XTC | adk_oplsaa.xtc, cobrotoxin.xtc, YiiP_lipids.xtc, aux_edr.xtc, xyz_random_walk.xtc, xtc_test_only_10_frame_10_atoms.xtc, test.xtc |
| TRR | adk_oplsaa.trr (velocities, forces), cobrotoxin.trr, trr_test_only_10_frame_10_atoms.trr, surface.trr, test.trr |
| DCD | adk_dims.dcd, adk_dims2.dcd, adk_gbis_tmd-fast1_NAMD.dcd, SiN_tric_namd.dcd, tip125_tric_C36.dcd, ifabp_apo_100mM.dcd, watdyn.dcd, test.dcd |

`empty.dcd` (0 bytes) is listed separately: every reader is expected to
refuse or return no frames; it is not counted in the pass rule.

Large files (over 256 MiB, the old `read_trajectory` byte limit), built
from real frames only:

- `big.xtc`, `big.trr`: adk_oplsaa.xtc / adk_oplsaa.trr concatenated
  whole until the file exceeds 256 MiB (XTC and TRR frames are
  self-contained, so concatenation is a valid trajectory, as with
  `gmx trjcat`).
- `big.dcd`: adk_dims.dcd frames written repeatedly by mdtraj's
  `DCDTrajectoryFile` until over 256 MiB (MDAnalysis' `DCDWriter` needs an
  AtomGroup, which a topology-free run does not have).

## What is compared

Readers: chematic `TrajectoryReader` sequential iteration and indexed
access, MDAnalysis low-level readers (`XTCReader`, `TRRReader`,
`DCDReader`, no topology), mdtraj `XTCTrajectoryFile`,
`TRRTrajectoryFile` (velocities and forces requested) and
`DCDTrajectoryFile`.

Per frame: positions (Å), cell (lengths and angles derived from the
matrix; DCD in MDAnalysis' convention, cosines), velocities (Å/ps) and
forces (kJ/(mol Å)) where stored, time (ps) and step where the format
stores them.

Tolerances (float32 storage, unit conversions in different precision):
|a − b| ≤ 1e-4 + 1e-6·|b| for positions, velocities, forces and cell
lengths; 1e-3° for cell angles; 1e-6 ps for time; steps exact; frame
counts exact.

Indexed access: 200 random frame numbers (seed 20261210; all frames when
fewer) read with `reader[i]` must equal the sequential frame bit for bit.

Memory: peak RSS above the interpreter baseline (`ru_maxrss` of a
separate process per reader) for one sequential pass plus 200 random
reads on each big file.

## Pass rule

1. Every listed file: chematic agrees with MDAnalysis and with mdtraj on
   every frame within the tolerances, wherever that library reads the file
   (a library refusal is recorded, not counted against chematic; a chematic
   refusal of a file both libraries read is a failure).
2. Indexed reads equal sequential reads on every file.
3. On each big file chematic reads every frame, and its peak RSS increase
   is at most 100 MiB.

Times are recorded but are not part of the pass rule.
