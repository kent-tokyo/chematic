# GRO writer independent-reader checks

The Rust `gro_roundtrip` example reads and rewrites three existing fixtures:
MDAnalysisTests 2.11.0 `two_water_gro_multiframe.gro` (two frames), its
`coordinates/test.gro` (one frame with velocities and a triclinic cell), and
the repository's Open Babel `cell.ob.gro` (one frame with a triclinic cell).
The MDAnalysisTests source archive SHA-256 is
`5edeb5b01805da728b202103aa8d2b5974a37f1005ab1fe0150ed7d59702d2ea`.
The input and output hashes and local debug executable hash are recorded in
the JSON files. The external MDAnalysisTests data are not redistributed here.

Chemfiles 0.10.4 read all four source and rewritten frames. Atom counts,
atom names, residue names and IDs, positions and cell matrices agreed for
every frame; the maximum absolute numerical difference was zero in this
comparison. Its exposed velocity arrays also agreed, but chemfiles reported
velocity arrays even for fixtures whose source rows have no velocities. This
check alone therefore does not establish velocity-presence preservation.

MDAnalysis 2.11.0 compared three source/output files independently. Atom
names, residue names and IDs, coordinates, and cell parameters agreed; the
velocity fixture had matching velocities and the other two had no velocities
in either file. Its GRO reader exposed only the first frame of the multiframe
fixture, so the second frame is checked here only by chemfiles and the Rust
round-trip tests. Neither reader check compares source text, title spelling,
GRO atom serial numbers, arbitrary precision, or all real-world files.

Run from the repository root with the indicated packages and source archive:

```sh
cargo build -p chematic-trajectory --example gro_roundtrip --offline
python validation/gro-write-2026-12/compare.py \
  target/debug/examples/gro_roundtrip /path/to/MDAnalysisTests/data > results.json
python validation/gro-write-2026-12/compare_mda.py \
  target/debug/examples/gro_roundtrip /path/to/MDAnalysisTests/data > mdanalysis-results.json
```

These tests use a local debug executable, not a released package. Numeric
rounding, supported fields and rejected data are documented in the
[GRO trajectory reference](../../docs/reference/gro-trajectory.md).
