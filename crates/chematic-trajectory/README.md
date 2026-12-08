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

The GRO adapter reads concatenated frames with explicit byte, atom, line and
frame limits. Positions, velocities and box vectors are converted from nm and
nm/ps to Å and Å/ps; an all-zero box becomes `None`. Atom and residue labels
and numbers must remain in the same row order. Repeated identical labels and
numbers cannot independently establish atom identity; topology correspondence
remains the caller's responsibility. Title, names and source text remain on
the source frame. GRO title time is not inferred.

The DL-POLY HISTORY adapter iterates a previously parsed document and sorts
records by atom ID, checking that the name associated with each ID stays the
same. HISTORY does not embed its unit system, so callers supply length and
velocity conversion factors. Source metadata, including forces and integration
timestep, remains on the source frame; elapsed time is not inferred. The
existing HISTORY parser materializes the whole document and is not a streaming
reader.
