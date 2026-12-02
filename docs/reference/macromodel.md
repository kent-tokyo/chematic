# MacroModel records

`parse_macromodel` and `write_macromodel` support the 19-field per-atom layout
written by Open Babel's `mmd` and `mmod` formats. Rust and Python use these
names; WASM exposes the `_json` counterparts. The record retains the header
text after the atom count, numeric MacroModel atom type, all six neighbor and
bond-order slots, XYZ coordinates, two uninterpreted integer columns, and
partial charge. Type numbers are retained as force-field types; the API does
not claim they are atomic numbers or infer elements, atom-level formal
charges, isotopes or stereochemistry. Neighbor and bond-order slots are
validated for index range, duplicate neighbors and self-reference, but
reciprocity is not inferred or enforced.

The writer uses fixed columns compatible with Open Babel: six decimal places
for coordinates and five for charges. It rejects values or integers that do
not fit those columns exactly, rather than silently rounding or shifting a
field. Reading rejects unsupported row shapes and additional records. Input is
limited to 16 MiB and 99,999 atoms, with tighter WASM limits.

Open Babel 3.2.1 emitted ethanol, ethene, benzene and ammonium fixtures. For
ethanol, chematic's coordinates and connectivity matched the frozen PubChem
CID 702 3D record. chematic preserved every represented field and wrote an
identical ethanol file. Open Babel converted each original and chematic rewrite
to identical MOL2 output, including atom types, coordinates, bond orders and
partial charges at MOL2 output precision. Both `mmd` and `mmod` names were
checked for ethanol. This does not establish interoperability for all
MacroModel dialects, force-field typing or chemical properties.

Open Babel fixture SHA-256: ethanol
`3e3d910bcbcf61ba441dfe251053e99e54043526d5018dd9bda4d49eecb24b6a`, ethene
`cb4bf66398567ffd8710dfa63da38d5001451665e9d01a5816f769f9484d38ee`, benzene
`6b51962e558e9cd6ad910a49d352bc16dbc09fb6bf4c393bd313b81e8cac3913`, ammonium
`2dca6b0b4feb36a06619da43ce130a1c9aacb01d014858565faa264cce6a6082`.
