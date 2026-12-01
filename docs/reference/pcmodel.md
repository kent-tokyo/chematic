# PCModel records

`parse_pcmodel` and `write_pcmodel` support the `pcm` layout emitted by Open
Babel: a title, `NA` count, `ATOMTYPES 1`, sequential `AT` rows with numeric
PCModel atom types, XYZ coordinates, optional neighbor/bond-order pairs and an
explicit partial charge. Rust and Python use these names; WASM exposes the
`_json` counterparts. Atom type numbers are retained as codes, not interpreted
as atomic numbers. The record preserves connection order and does not infer
reciprocity. It rejects self-references, duplicate neighbors and references
outside the atom list.

The bounded parser refuses non-sequential IDs, other atom-type schemes,
missing charge fields, unsupported cards, extra records and non-finite numbers.
It does not infer atomic elements, formal charges, isotopes, stereochemistry or
implicit hydrogens. Writing normalizes layout and floating-point spelling.
Input is limited to 16 MiB, 100,000 atoms and one million directed bond
entries; WASM applies tighter input and atom limits.

Open Babel 3.2.1 generated ethanol, ethene, benzene and ammonium fixtures. For
ethanol, chematic's coordinates and connection/order pairs match frozen
PubChem CID 702 3D data. Open Babel converted each original and chematic rewrite
to MOL2 with identical atom and bond records, including partial charges at
MOL2 output precision. The MOL2 title differed because Open Babel used the
input filename in each case; title interchange is therefore not established.
Open Babel's PCModel reader maps bond code 9 to a single bond; chematic keeps
the numeric code without making that conversion. The PCModel program itself
and other dialects or atom-type schemes were not verified.

Fixture SHA-256: ethanol
`c7801af73f6dd91769ae7e27cee55ed9b6a12a7ec79f03d692c02e7a93e2b61d`, ethene
`a8cf3ebd1c6018932f335eb67fa1bbaad1d172277cac8449516a050e9ff15f61`, benzene
`a9627688c028f1a1e6469275325fd8f3b2f8a25721a15a59d71f85f57937d6d4`, ammonium
`dc83393fa95ec254fbb07e03979c40728b9182da65ec0adba5cbd4a16fffa8ba`.
