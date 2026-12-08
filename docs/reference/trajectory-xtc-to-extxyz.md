# XTC to Extended XYZ

`chematic trajectory-xtc-to-extxyz` streams a GROMACS XTC file to Extended
XYZ. XTC contains no element names: supply a whitespace-separated file with
one element symbol per atom, in the same order as the XTC coordinates.
For example, an `elements.txt` containing `C C O` describes three atoms.
The tool verifies the count, but it cannot determine whether the supplied
symbols or ordering are chemically correct.

```sh
chematic trajectory-xtc-to-extxyz \
  --input trajectory.xtc --elements elements.txt --output trajectory.extxyz
```

Coordinates and cell vectors are written in Å. Each frame's XTC step and time
in ps are stored as Extended XYZ `step` and `time_ps` metadata; the XTC cell is
stored as `Lattice`. Compressed frames also include `xtc_precision_per_nm`,
the stored integer units per nm. Raw-float frames have no such field. The
metadata describes the quantization grid, not the accuracy of the coordinates
before XTC encoding. No periodicity flags or bonds are inferred. If the axes
are known, supply them explicitly, for example `--pbc "T T F"`; the output
then contains `pbc="T T F"`. With no `--pbc`, the field is omitted and
readers may choose their own defaults. The flag records the caller's choice;
the converter cannot determine whether it matches the simulation or whether
the selected axes form a physically valid periodic cell. XTC cannot supply
velocities or forces. The original binary encoding is not preserved; output
coordinates are subject to the input XTC's quantization and floating-point
precision.

When the output has no `pbc` field, some Extended XYZ readers infer a
default from `Lattice`. For example, ASE
3.26 treats the cell as periodic along all axes when `pbc` is omitted. This
is a reader interpretation, not periodicity recovered from the input; verify
the flags against the simulation before using downstream periodic calculations.

The converter holds at most one decoded frame and one serialized frame, plus
the element list. Use `--max-input-bytes`, `--max-output-bytes`, `--max-atoms`
and `--max-frames` to set limits. The default input/output limits are 1 GiB,
the default frame limit is 1,000,000, and `max-atoms` cannot exceed 1,000,000.
Empty XTC files, malformed frames, count mismatches and limit violations fail.

The destination must not already exist. The converter writes a temporary file
in the destination directory, then creates the destination with a hard link;
a filesystem that does not support that operation returns an error. A normal
error removes the temporary file and does not publish a partial result. An
abrupt process termination can leave a temporary file in that directory.
