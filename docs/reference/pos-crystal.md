# POS crystal basis records

`parse_pos` reads one bounded POS crystal record in Rust and Python;
`parse_pos_json` exposes the same record in WASM. POS is separate from VASP
POSCAR, MDFF POSFF and plain XYZ. The supported layout has a positive atom
count and title, one `Basis Vectors:` section with the header `Atom Lattice
Coordinates Cartesian Coordinates`, a blank line, and exactly the declared
number of seven-column atom rows. A `Primitive vectors` section with three
`a(1) = x y z` through `a(3) = x y z` rows is optional.

Each atom retains its element number and the three lattice and three Cartesian
coordinates as separate finite numbers. Primitive vectors are retained when
present. Other lines remain in `source_text` but are not interpreted; in
particular, the title's space-group text is not decoded. The reader does not
infer bonds, convert units, verify consistency between fractional and
Cartesian columns, or execute a crystallographic symmetry expansion. It is a
reader; there is no POS writer or edited-source export.

The accepted layout was derived from the
[Open Babel 3.2.1 POS reader](https://github.com/openbabel/openbabel/blob/openbabel-3-2-1/src/formats/posformat.cpp).
The regression fixture is synthetic, SHA-256
`fad31a070024b96595f89b34b996d1128ad2605529698300e468e181b107cf4e`.
Open Babel 3.2.1 conversions of that fixture to XYZ and MOL on standard input
both timed out after three seconds in this environment, so interoperability
with Open Babel and real-world POS files remains unverified.

The reader limits input to 16 MiB and 100,000 atoms; WASM also limits input to
1,000,000 bytes and output to 10,000 atoms. Unsupported table layouts, malformed
numbers and inconsistent atom counts are errors.
