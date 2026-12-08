# XTC → Extended XYZ interoperability and periodicity

A local test generated XTC files with MDTraj 1.11.0, converted them using the
unmerged #1817 CLI and read the outputs with ASE 3.26.0. This test uses the
#1817 integration snapshot and does not justify merging that snapshot instead
of its prerequisite PRs. The synthetic inputs used 9, 10, 50 and 500 atoms,
three frames, explicit element order, triclinic cell, varied time and steps.
For each size, the converter ran with all eight explicit periodic-axis
combinations and once with the flag omitted: 36 outputs, 108 frames total.

ASE read all coordinates, cell vectors, element symbols, time, step and XTC
precision as expected. The largest coordinate difference relative to MDTraj's
readback of its own XTC was 0.00000153 Å; this compares decoded data, not the
unquantized simulation input. The 9-atom raw-float XTC frames omitted precision
metadata; compressed frames reported 1,000 units/nm. All eight explicit PBC
combinations were read correctly by ASE in every frame. With the flag omitted,
the output had no `pbc` field, but **ASE 3.26.0 inferred all three axes as
periodic** from the lattice. That is ASE's interpretation, not information
contained in XTC; other readers may use different defaults.

The caller-specified PBC flags do not prove the periodicity or physical
validity of the simulation cell. This small synthetic sample does not cover
all XTC encodings, downstream Extended XYZ parsers or physical trajectories.
The underlying files and all observed cases are identified in `results.json`.
The script verifies 1,231 installed ASE and 102 installed MDTraj wheel files;
NumPy and operating-system libraries are outside that verification. A second
run reproduced the report byte-for-byte.

```sh
cargo build -p chematic-cli --no-default-features --locked --offline
PYTHONPATH=/path/to/mdtraj/site:/path/to/ase/site python3 -s \
  scripts/validation/verify_xtc_extxyz_ase.py \
  --binary target/debug/chematic \
  --mdtraj-wheel /path/to/mdtraj-1.11.0-cp313-cp313-macosx_10_13_universal2.whl \
  --ase-wheel /path/to/ase-3.26.0-py3-none-any.whl \
  --output /tmp/xtc-extxyz-ase.json
```
