# AMBER NetCDF trajectory: scope assessment

This assessment concerns the AMBER trajectory convention, not every NetCDF
file or the AMBER restart convention. Chematic does **not** currently read or
write AMBER NetCDF trajectories. This document makes no interoperability or
performance claim.

## Decision

AMBER NetCDF is useful for exchanging molecular dynamics trajectories and is
in scope for the trajectory library. Do not advertise or add it to automatic
format detection until a bounded reader and independent-file validation exist.
Investigate a pure-Rust NetCDF-3 backend first; keep it optional so existing
native and browser builds do not acquire an unmeasured dependency or size cost.
The backend choice and WASM support remain open until measured. NetCDF-4/HDF5
is a separate scope decision and must not be implied by NetCDF-3 support.

## Format and data model

The [AMBER convention in the AmberTools manual, section 6.11](https://ics.uci.edu/~sources/amber/AmberTools.pdf#page=137)
describes a frame dimension, atom dimension, three spatial components,
coordinates, time, optional cell lengths and angles, and optional velocities.
Its example labels positions and lengths in angstroms, time in picoseconds,
angles in degrees, and includes a velocity `scale_factor`. These are not
arbitrary NetCDF semantics: inspect the attributes and apply the convention's
scaling rather than assuming all data is already in the internal units.

`chematic_trajectory::Frame` stores positions and cell vectors in Å, time in
ps, velocity in Å/ps, and forces in kJ/(mol Å). Its cell is a full 3-by-3
matrix, while AMBER's lengths and angles do not encode an arbitrary matrix
orientation. Reconstructing a conventional orientation is potentially
lossy; writing a differently oriented cell with unchanged coordinates can
change periodic distances. Conversion must reject or explicitly report that
case, following the existing DCD orientation policy. Atom topology is not
supplied by `Frame`; a separate topology and matching atom order are needed.
Other variables and attributes must be preserved separately or reported as
lost, never silently claimed to round-trip.

## Backend tradeoffs

| Candidate | Evidence | Implications |
| --- | --- | --- |
| [`netcdf3` 0.6.1](https://docs.rs/crate/netcdf3/0.6.1) | Pure Rust; documents classic and 64-bit-offset NetCDF-3, record reads, and limitations including no file rewrite. | Candidate for an optional classic-format implementation. Confirm generic byte and seek APIs, license, MSRV, allocation limits, malformed-file behavior, and browser compilation in a prototype. Pure Rust alone does not prove browser usability or bounded memory. |
| [`netcdf` 0.12.1](https://docs.rs/crate/netcdf/0.12.1) | Rust bindings to netCDF-C; its documentation describes C library dependencies and optional static builds. | Broader NetCDF support may be useful on native systems, but adds native tooling/dependencies; browser availability and package cost would require separate work. Do not make it a default dependency. |

The `netcdf3` documentation mentions both record/slice reading and an
unsupported subset operation; resolve the precise supported operations against
the pinned source and tests before relying on either. A downstream project
also [reports a writer-close corruption issue](https://github.com/cool-japan/scirs/blob/master/scirs2-io/README.md)
for mixed fixed and record variables in 0.6.1. This is a third-party report,
not a reproduced Chematic finding; independently reproduce it before selecting
that writer or relying on its workaround.

## Acceptance before enabling a reader or writer

1. Identify the container version and AMBER convention/version independently;
   reject unsupported variants rather than guessing from `.nc` or a generic
   NetCDF magic number. Validate dimensions, types, lengths, units, scaling,
   finite values, and checked arithmetic before allocation.
2. Compare independent AMBER-produced files with chemfiles, MDAnalysis and
   MDTraj where their supported fields overlap. Cover multiple frames,
   nonperiodic and triclinic cells, f32/f64 where permitted, velocities with
   scale factors, truncated and malformed headers, and unknown attributes.
   Record versions, provenance, tolerances, and unsupported cases.
3. Verify frame-at-a-time native processing and random-access requirements on
   a seekable source. Measure peak memory on a trajectory of at least 1 GB;
   demonstrate that it does not grow with frame count. A whole-buffer browser
   implementation needs an explicit input limit and is not evidence of native
   streaming behavior.
4. For writing, independently read output and verify coordinates, time, cell,
   and velocities, including scaling and orientation. Define a loss report
   for extra attributes and incompatible source fields. Test writer-close and
   fixed/record-variable combinations; round trips through the same library
   alone are insufficient.
5. Measure native dependency/build effects and WASM compressed size against
   the same revision with the feature disabled; build and execute a real
   browser test before claiming browser support. Audit license and MSRV of the
   selected pinned dependency and its transitive dependencies.

Until these checks pass, use a supported trajectory format for interchange and
retain the original file when metadata preservation matters.
