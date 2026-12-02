# Chemical Resource Kit structures

`parse_crk` and `write_crk` support the `crk2d` DiagramStructure and `crk3d`
ModelStructure XML shapes emitted by Open Babel. Rust and Python use these
names; WASM exposes `parse_crk_json` and `write_crk_json`. A record retains the
structure kind, single group charge and spin, atom IDs, elements and XYZ
coordinates, and bond endpoints, numeric order and numeric style. Even the
Open Babel `crk2d` example can contain nonzero Z coordinates; all three values
are retained. Numeric style is retained without interpreting its semantics.

This is a single-property, single-group subset. Unknown elements or attributes,
additional fields, invalid references, duplicate bonds, non-finite values and
unrepresented XML content are rejected. XML layout and numeric spelling are
normalized; atoms are written before bonds. It does not reconstruct atom-level
formal charges, isotopes, stereochemistry, implicit hydrogen counts or other
information absent from this representation. Open Babel-generated charged
SMILES can omit implicit hydrogen atoms in this XML. Limits are 16 MiB,
100,000 atoms and 500,000 bonds, with tighter WASM input and atom limits.

The Open Babel 3.2.1 ethanol 2D and 3D fixtures match the frozen PubChem CID 702
elements, atom-ordered coordinates and bond endpoints/orders; Open Babel read
chematic's output with the same ethanol atoms, coordinates and single bonds.
The benzene fixture retains six `1.5` bond values through chematic, and its
Open Babel SDF conversion matches conversion of the original CRK fixture, but
uses SDF bond value 5. The ammonium fixture's group charge survives chematic's
own roundtrip; Open Babel's SDF conversion of both original and rewritten
fixtures lacks a formal charge. These probes do not establish general aromatic,
charge, style or stereo interoperability with Open Babel.

Fixture SHA-256 values: ethanol 2D
`4c3874b14660be8e63a191104b697b6ea9e9e31f8f8999feee0b7ba2b1c7d985`,
ethanol 3D `adee724601e3ff8e2e7ea684b8b6af274cf8fd906e37f8e6510a689ac92d36df`,
benzene `eda77f9e0af0049396d801ef8d6dc1e62ec606451f05a3744b419cbf713ae4be`,
ammonium `7f923f96d499a59ae315f58354d4c1a6fc697fb920792924a28a8c45e3bcd4b3`.
