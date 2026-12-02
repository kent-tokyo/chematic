# Molpro Cartesian geometry input

`write_molpro_geometry` in Rust and Python, and
`molpro_geometry_from_json` in WASM, write a Molpro geometry declaration from
an ordered list of atomic numbers and Cartesian positions in angstroms. The
output explicitly selects `geomtyp=xyz` and `angstrom`, then includes an XYZ
atom count, title and rows inside the geometry block. See the
[Molpro molecular geometry manual](https://www.molpro.net/manual/doku.php?id=molecular_geometry)
for the XYZ form and unit rules.

The API writes geometry only. It does not supply charge, spin, basis set or
calculation method; those must be selected separately. Empty atom lists,
unknown elements, non-finite coordinates and fields outside the atom record
are rejected. The Open Babel probe read the embedded XYZ and recovered the
expected element order and coordinates for a water molecule. A Molpro
executable was not available, so running this output in Molpro is unverified.
