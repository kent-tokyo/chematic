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
Open Babel 3.2.1 converted that fixture to XYZ and CIF when run outside the
restricted sandbox. The saved XYZ has the same title, elements and Cartesian
coordinates; the CIF reports the 4 Å cubic cell and matching positions. Rust
regression tests compare these outputs with the POS reader. XYZ output SHA-256
is `8f7d4eb89af018d1a3ff1c94b16087a0c3c9f7125faf8355c8b9ad76e85bba0`;
CIF output SHA-256 is
`48bc476cefccc544b196a3996104bad6f4ae178493a09807008786edc5262529`.
The same conversion timed out inside the restricted sandbox. This single
synthetic case does not establish real-world POS or broader dialect coverage.

The reader limits input to 16 MiB and 100,000 atoms; WASM also limits input to
1,000,000 bytes and output to 10,000 atoms. Unsupported table layouts, malformed
numbers and inconsistent atom counts are errors.
