# chematic-trajectory

This crate provides streaming XYZ, Extended XYZ and LAMMPS dump adapters and
RMSD and RMSF calculations. Coordinates in common frames are in Å. RMSD
uses a proper rotation on the selected atoms. RMSF is the population fluctuation
of input coordinates. Align and unwrap frames before accumulating when needed.

XYZ checks the ordered element sequence, but cannot detect exchanges of atoms
of the same element. Extended XYZ source metadata and properties are retained
in the source frame. LAMMPS coordinates are sorted by atom ID and the ID set
is checked for each frame. The existing dump parser stores columns as f64, so
large or non-integer IDs can already have been rounded on parsing. IDs at or
above 2^53, nonpositive IDs, and duplicates are rejected. The caller must
supply the length-to-Å conversion. Original box origin, boundary flags and
other columns are retained in the source frame. No time is inferred from the
step index.

Neither reader interprets periodic boundary flags for analysis. Common frame
coordinates do not imply wrapping, unwrapping, or molecule reconstruction.
`periodic::minimum_image` explicitly assumes all three axes are periodic and
uses a bounded image search, including for skewed cells. Ill-conditioned cells
or displacements exceeding its numeric and search limits return an error.

`TrrReader` reads GROMACS TRR with explicit byte, atom and frame limits.
It supports 4- and 8-byte reals and optional coordinate, velocity, force, box,
virial and pressure blocks. Coordinates and box vectors are converted from nm
to Å and velocities from nm/ps to Å/ps. Forces remain in kJ/(mol nm).
Legacy input-record, energy, topology and symbol blocks, inconsistent sizes
and changing atom counts are rejected. Frames without positions cannot be
projected to the common positional frame, but retain their other data.

`XtcReader` reads standard magic-1995 XTC frames, including compressed
coordinates, with explicit byte, atom and frame limits. Positions and cell
vectors are converted from nm to Å. Precision is stored by XTC in the file;
coordinate quantization is inherent. The newer large-system magic is not
supported. Errors terminate iteration.

For XTC, `XtcReader::next_with_metadata` returns the common frame alongside the
source precision in integer units per nm for compressed coordinates. The grid
spacing is `10 / precision_per_nm` Å. Raw-float frames (up to nine atoms)
return `None`: they do not contain a compressed precision field. This metadata
alone does not certify the accuracy of the coordinates before they were saved.
