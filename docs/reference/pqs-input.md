# PQS inline Cartesian input

`parse_pqs` and `write_pqs` support the `TEXT` and `GEOM=PQS` inline
Cartesian template emitted by Open Babel, in Rust and Python. WASM exposes
`parse_pqs_json` and `write_pqs_json`. The record has a title and atoms, each
with an atomic number and a Cartesian position in angstroms. No bonds, charge,
spin or electronic calculation settings are inferred. Input is limited to 16 MiB
and 100,000 atoms; non-finite coordinates are refused.

The reader accepts case-insensitive element symbols and `D` exponents. It
refuses additional cards, coordinate columns, external geometry files,
`BOHR` and other geometry modes, comments and atom labels. These are not
necessarily invalid PQS, but are outside this adapter's representation. The
writer normalizes the layout and emits enough digits to preserve finite f64
coordinates. This template alone is not evidence of a runnable PQS calculation.

Open Babel 3.2.1 wrote the water and PubChem CID 702 ethanol fixtures; chematic
reads and rewrites both. The ethanol elements and coordinates agree with the
frozen PubChem 3D record. Open Babel read chematic rewrites of both fixtures;
its XYZ output had the same elements and positions at XYZ's five-decimal
precision. Its XYZ title was the input filename, so this does not establish
round-trip title interoperability. PQS execution was not tested.

Fixture SHA-256: water
`7a713365e36c7ddb35ca1411e885b25db0d31868e243ce3b1f3e601ed889a008`, ethanol
`b882d21cc4db1253dd78980a9a702d215fb958123635ea84bdaa906509eebfad`.
See the [PQS manual](https://www.pqs-chem.com/downloads/PQS-man-v4.0.pdf) and
[Open Babel PQS implementation](https://github.com/openbabel/openbabel/blob/openbabel-3-1-1/src/formats/PQSformat.cpp)
for broader format details.
