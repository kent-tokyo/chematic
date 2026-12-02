# Cacao Cartesian structures

`parse_cacao` and `write_cacao` support the `caccrt` layout emitted by Open
Babel: title, atom count and `DIST 0 0 0` flags, six comma-separated `CELL`
values, and element plus three comma-separated coordinates for each atom.
Rust and Python use these names; WASM exposes the `_json` counterparts. The
six cell values are retained numerically without inferring periodicity or
converting coordinate systems. The API does not infer bonds, charge, isotope
or stereochemistry. It accepts Fortran `D` exponents and normalizes layout
and numeric spelling on writing. Other modes, flags and extra content are
refused. Input is limited to 16 MiB and 100,000 atoms, with tighter WASM limits.

Open Babel 3.2.1 generated the ethanol fixture from the frozen PubChem CID 702
3D structure; chematic reads and rewrites it with matching elements and
positions. Open Babel reread the chematic output to XYZ with matching elements
and coordinates at its output precision. In a separate synthetic probe with
CELL `5.5,6,7,75,85,100`, Open Babel CIF output contained those six cell values,
but labeled the unchanged input coordinate values as fractional. This does
not establish general coordinate-system or physical-cell semantics; no real
periodic Cacao fixture was checked.

Fixture SHA-256:
`4d5bdc03d446bebc9b41c5e8976cd39d88be9593a47f2c3d71f54cc8a69738b8`.
