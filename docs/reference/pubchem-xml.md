# PubChem compound XML

`parse_pubchem_xml` reads an NCBI `PC-Compounds` XML document into a structure
projection in Rust and Python. WASM exposes `parse_pubchem_xml_json`. Each
compound reports its CID, atom IDs, elements, atom charges, isotopes and
radicals, bond endpoints and order codes, total charge, and complete conformers
in atom order. Each conformer retains the original coordinate-type codes,
including unit codes when present; coordinates are not converted. The parser
reuses chematic's PubChem JSON structural validation after translating these
fields. Multiple compounds and conformers are supported within the limits.

The returned `source_xml` is the original complete XML snapshot, including
stereo descriptions, properties, labels, coordinate annotations and other
metadata that the structural projection does not interpret. Changing the
projection does not mutate `source_xml`. `write_pubchem_xml` applies supported
coordinate edits to that snapshot, preserving all other bytes. It refuses
changes to atom or bond structure, charges, isotopes, conformer counts,
dimension or unit codes; 2D Z coordinates cannot be edited. The edited result
is reparsed and checked. Coordinate-derived properties such as conformer
energies and fingerprints remain unchanged and may no longer describe edited
coordinates; they are not recalculated. WASM exposes
`write_pubchem_xml_json`. No stereochemistry is applied. For example, 2D
coordinates with `units-unknown` are not claimed to be angstroms. The parser does not perform complete XSD
validation. It rejects mixed element namespaces, mismatched known enum
name/code pairs, duplicate structural blocks and atom IDs, invalid bonds,
incomplete conformers, ambiguous dimensions, conflicting units and non-finite
or underflowing coordinates. It accepts `PC-Compounds` roots in the NCBI
namespace or without a namespace. Limits are 16 MiB, 1,000 compounds, 100,000
atoms in total and one million XML elements; WASM has tighter input and atom
limits.

The frozen [PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) XML
fixtures were retrieved for ethanol CID 702 and caffeine CID 2519 (3D),
ammonium CID 223 and heavy water CID 24602 (2D). Ethanol and caffeine atom,
bond and conformer fields match the existing frozen PubChem JSON records.
Open Babel 3.2.1 read all four XML files and produced the same atom elements,
bond endpoints/orders and coordinates at SDF output precision. Its SDF output
for ammonium did not contain the XML's +1 atom charge, and its output for heavy
water did not contain the two deuterium isotope labels; chematic's projection
retains both. Multiple compounds and conformers were also checked using a
synthetic duplication of the ethanol fixture. A coordinate-edited ethanol XML
was also read by Open Babel: its changed coordinate, remaining atoms and bonds
matched the expected SDF at output precision. These checks do not establish
complete PubChem XML or Open Babel stereo/metadata compatibility.

Fixture SHA-256: CID 702
`d3a235155ede2f75c3da01d85da298b313a865d64cfd9e3735f400677878156c`, CID 2519
`e57b25db3751763101fa87b161e81a629a51abfe2d82d37a0a7a38cfcfc8bec3`, CID 223
`00b5eaa2f9240c7e8b9b9362995cc1b4132d2bc7e398c29f0c752ddd1d9ad62a`, CID 24602
`7538e4a6e9b806ca3c131652977cb00d1e8a96e1b38d8c48897ad16f11fd4256`.
