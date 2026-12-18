# MDAnalysis and MDTraj position comparison

This extends `expanded.md` with two additional independent readers on the same
53 distinct fixture hashes from MDAnalysisTests 2.11.0, chemfiles/tests-data and
MDTraj. These are existing test fixtures, not 53 independent simulations. Their
versions, source revisions, archive hashes and limitations are recorded there.
The Chematic wheel was built from #2282 commit
`047b7929ddcdf60bb4c45fe026ca9a0780f1d8bc`. The references are MDAnalysis
2.11.0 and MDTraj 1.11.2, with NumPy 2.5.5 on the host recorded in the JSON.

Run `python compare-three.py mda=/path/to/MDAnalysisTests/data
chemfiles=/path/to/tests-data mdtraj=/path/to/extracted-mdtraj > results.json`
with the indicated Python packages and Chematic wheel installed. Every file is
processed in a separate subprocess with a 90 second timeout, preventing one
native reader failure from terminating the complete batch. Each library is
opened separately; a Chematic exception does not prevent either reference read.
Third-party stdout, stderr and Python warnings are suppressed, so warnings about
truncated data are not captured in the JSON. All files in this run produced a
worker result; each successful reader was iterated through all reported frames.

Chematic and MDAnalysis both returned equal frame counts and position-array
shapes for 47 files, 3,389 frames. Their largest absolute position difference
was 0.00006103515625 Å in `xtc/large_diff.xtc`. Chematic and MDTraj likewise
returned equal frame counts and shapes for 47 files and 3,389 frames; their
largest absolute difference was 0.25 Å in the same XTC fixture. The latter is
consistent with single-precision nanometer rounding, documented and tested in
#2291. The result JSON records each reader's failures and each comparison.

These results compare positions only, not cell matrices, velocity, force,
metadata, simulation fidelity, speed or memory. DCD decoding uses Chematic's
`auto` cell convention, which is ambiguous for some inputs. MDAnalysis and
MDTraj output positions as float32, while Chematic preserves f64 values. The
MDTraj XTC/TRR coordinates are promoted to float64 before converting from nm to
Å; MDAnalysis returns Å in float32. The sets contain shared and deliberately
invalid files, and the libraries may share implementation ancestry. These
measurements do not establish general compatibility or an accuracy ranking.
