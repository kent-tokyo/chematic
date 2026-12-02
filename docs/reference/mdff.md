# MDFF POSFF and CONTFF

`parse_mdff` and `write_mdff` exchange bounded POSFF/CONTFF geometry records
in Rust, Python and WASM. An explicit companion API accepts or returns IONS.POT
per-type masses and charges. A companion without a label line is accepted
when it contains `mass` or `qch`: values are associated by the POSFF/CONTFF
type order. A labeled companion must match that order. An unlabeled file does
not identify its own types, so callers must provide the matching companion.
Both Cartesian and fractional coordinates are
represented, together with the cell and ordered atom types. The writer rejects
atom order that would break the type groups. See the format capability matrix
for the supported subset.

For generic type names, the separate Rust `parse_mdff_labeled` and
`write_mdff_labeled` APIs retain case-sensitive labels instead of inferring
elements. Their `_with_ions` variants accept or return an explicit companion.
Python exposes `parse_mdff_labeled_with_ions` and
`write_mdff_labeled_with_ions`; WASM exposes their `_json` counterparts.
Each atom has `type_index`, `position`, and optionally `extra_values`: exactly
zero or six finite additional numeric columns are retained in order, without
assigning units or physical meaning. Unsupported column counts, type/row
mismatches and nonfinite values refuse. Labels use up to 64 ASCII letters,
digits, `_`, `+`, `-`, or `.` and are not interpreted as elements. As with
the element-based API, atoms must be grouped by type and companion labels must
match the declared order. Numeric values are preserved, not source spelling.

A local Open Babel 3.2.1 probe read two chematic-generated water `POSFF` files,
one Cartesian and one fractional, with a 10 Å cubic cell. When run outside
the restricted sandbox from the directory containing the file, the command
`obabel -iMDFF POSFF -oxyz -ab` returned the expected elements and Cartesian
positions for both. `-ab` disables bonding. The four input/output fixtures are
checked by `mdff_contract.rs`; each output XYZ has SHA-256
`5f7cf5a4096bd420b2ddcb650b5e13ca5ad3a9813dfbdffe23fc7f6f63ebce8b`.
This check uses one synthetic geometry and does not establish full MDFF
interoperability or independently verify all cell properties.

An additional synthetic fractional POSFF has a skew cell with Si/O types in
that order. Open Babel 3.2.1 read the chematic output, with trailing line
whitespace removed, using `-ab` and
produced XYZ and CIF. The fixed Rust contract compares XYZ atoms and Cartesian
coordinates against the matrix product, and compares CIF cell lengths and
angles against calculations from the original vectors at output precision.
This probe did not use IONS.POT. Fixture SHA-256 values, in POSFF/XYZ/CIF order,
are `1941bd58416573c6c1423560cd71c5430c3dab95854b594bffc717e47a04cf13`,
`52023fc82c743dab29836a075380c96088b769f0f61cfb09b489a7e8636b9eef`, and
`b4ce94911be4ed8e91e1b1258599959966562505d76a59a79290feb6840cc97b`.

## Upstream MDFF examples

The [MDFF Google Code source archive](https://storage.googleapis.com/google-code-archive-source/v2/code.google.com/mdff/source-archive.zip)
contains original project examples. Its SHA-256 is
`83bbc6d751909359a1b8df891abf8736c4823805a230f05aa3ebf7458428b4ad`.
The archive is not bundled here; its [project metadata](https://storage.googleapis.com/google-code-archive/v2/code.google.com/mdff/project.json)
identifies the source license as GPL-2.0. With a locally built Python binding,
run `python tools/format_audit/check_mdff_archive.py /path/to/source-archive.zip --openbabel`
to verify the pinned archive and example hashes without unpacking the archive.
The `--openbabel` check writes the geometry to a temporary POSFF, requires Open
Babel, and runs it without an IONS.POT companion. It may need to run outside
environments that block Open Babel's plugin loading.

In the local run, trunk example `ex9` preserved all 200 positions, O/Si/B
type order, cell, masses and charges through chematic's POSFF/IONS.POT
roundtrip. Without the companion, Open Babel 3.2.1's XYZ output had the same
ordered elements and coordinates, with maximum difference `0.000004996` Å
at its five-decimal output precision. Trunk example `ex6`, with 256 argon
atoms, also roundtripped through chematic. Example `ex1/ref/CONTFF` has 256
atoms of generic type `A`, each with six additional numeric fields. The
labeled Rust/Python/WASM path retains these fields; the element-based API
continues to reject `A` rather than inventing an atomic number. These results do not establish Open Babel
companion-file interoperability or support for arbitrary MDFF types.

The Open Babel reader opens a named input file; piping MDFF on standard input
returned zero molecules in this environment. When a chematic-generated IONS.POT
containing per-type masses and fractional charges was placed next to `POSFF`,
the local Open Babel process terminated with signal 10 for both XYZ and MOL2
output. This is an observed tool/environment result, not a general statement
about MDFF or Open Babel versions. No reverse IONS.POT compatibility is claimed.

Additional local Open Babel 3.2.1 probes isolate two distinct issues. With the
fixed chematic water POSFF and a qch-only IONS.POT containing
`qch = -0.8d0 0.4d0` **without** a final newline, Open Babel completed, but
its SDF output contained formal charges `[0, 0, 0]`. With integer values
`qch = -1d0 1d0`, the same procedure gave formal charges `[-1, 1, 1]`.
The corresponding SDF files are retained as regression observations; this is
not preservation of fractional partial charge semantics. Adding a final
newline to the fractional qch-only input terminated the local process by
signal 11, while the chematic-generated companion containing a comment line
terminated it by signal 10. The input variants were run from a temporary
directory with a file named `POSFF` and a four-second timeout; core dumps were
disabled. Other Open Babel versions and platforms may behave differently.
The [Open Babel 3.2.1 MDFF reader](https://github.com/openbabel/openbabel/blob/openbabel-3-2-1/src/formats/mdffformat.cpp)
assigns the parsed per-type value to its formal-charge field. Do not treat the
qch-only case as a lossless companion-file workaround.
