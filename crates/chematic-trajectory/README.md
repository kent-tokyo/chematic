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
`periodic::wrap` takes an explicit cell origin. `Unwrapper` accumulates
nearest-image atom displacements for a fixed cell. It assumes each displacement
between saved frames is uniquely recoverable from the nearest image and does
not reconstruct bonds or support a varying cell.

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

`DcdReader` reads DCD trajectories with 32- or 64-bit Fortran record markers
and explicit limits. It supports either byte order and fixed-atom trajectories, rejects
four-dimensional coordinates, and preserves unit-cell values as stored.
`DcdFourDimensionalReader` is a separate opt-in reader that retains the fourth
coordinate as well as the three spatial coordinates. Its fourth-coordinate
units and interpretation depend on the writer. Files combining fixed atoms
and a fourth coordinate are not supported.
Fixed-atom streaming and indexing retain the first frame as a reference. DCD
cell encodings differ between writers, so select the source convention explicitly
when known. The optional `Auto` convention is a heuristic and can misclassify
ambiguous values. DCD time units are not inferred.

The GRO adapter reads and writes concatenated frames with explicit byte, atom, line and
frame limits. Positions, velocities and box vectors are converted from nm and
nm/ps to Å and Å/ps; an all-zero box becomes `None`. Atom and residue labels
and numbers must remain in the same row order. Repeated identical labels and
numbers cannot independently establish atom identity; topology correspondence
remains the caller's responsibility. Title, names and source text remain on
the source frame. GRO title time is not inferred.
The writer retains labels and cell/velocity data, with explicit numeric
rounding and loss checks; see the [GRO reference](../../docs/reference/gro-trajectory.md).

The DL-POLY HISTORY adapter iterates a previously parsed document and sorts
records by atom ID, checking that the name associated with each ID stays the
same. HISTORY does not embed its unit system, so callers supply length and
velocity conversion factors. Source metadata, including forces and integration
timestep, remains on the source frame; elapsed time is not inferred. The
existing HISTORY parser materializes the whole document and is not a streaming
reader.

For XTC, `XtcReader::next_with_metadata` returns the common frame alongside the
source precision in integer units per nm for compressed coordinates. The grid
spacing is `10 / precision_per_nm` Å. Raw-float frames (up to nine atoms)
return `None`: they do not contain a compressed precision field. This metadata
alone does not certify the accuracy of the coordinates before they were saved.
