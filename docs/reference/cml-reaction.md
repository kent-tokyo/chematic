# CML Reaction graph exchange

`parse_cml_reaction` and `write_cml_reaction` exchange a single reaction's
molecular graphs through `ReactionDocument` in Rust, Python, and WASM. They
accept `cml`, `mechanism`, `reactionList`, or standalone `reaction` roots; a `cml` or `mechanism` wrapper may contain a single `reaction` or `reactionList`. Molecules can
be inline or referenced from a `moleculeList` under `cml`. References may be
on the component (`reactant`, `product`, or `substance`) or on its child
`molecule`; a molecule may also appear directly inside a role list with coefficient one; specifying both a component reference and a child is refused.

Reactant and product `count` attributes become component coefficients. The
reader accepts positive `u32` counts in decimal or scientific notation when
the value is exactly an integer, such as `2.0` or `2e0`; the writer emits integer
spellings. Conversion is exact and does not round fractional values.
A `count` attribute on a reactant appears in this
[CML reaction example from the University of Cambridge](https://api.repository.cam.ac.uk/server/api/core/bitstreams/4f178663-df3b-4914-b3fc-c2b050ed9bd6/content#page=181).
The chematic document model cannot represent non-integer coefficients. Fractional,
zero, negative, and out-of-range counts are refused. Agent
counts other than one are also refused.

The graph-only API refuses coordinates. The separate
`parse_cml_reaction_geometry` and `write_cml_reaction_geometry` APIs retain
complete per-atom 2D coordinates (`x2`, `y2`), 3D coordinates (`x3`, `y3`,
`z3`), or both, for each component. They are exposed in Rust, Python and WASM.
Geometry records are keyed by component ID and coordinates follow the parsed
SMILES atom order; when editing SMILES, callers must keep those coordinates
aligned. Missing individual coordinates, mixed coordinate availability within
a molecule, non-finite values, unknown component IDs, duplicate geometry
records and atom-count mismatches are refused. Referenced molecules carry their
coordinates to each referencing component. XML identifiers and layout are
normalized; the existing CML conversion can make inferred hydrogens explicit in
SMILES on rewrite.

The coordinate-aware document also retains the reaction element's optional
`id` and `title` attributes as `reaction_id` and `reaction_title`. These are
separate from the internal `ReactionDocument` IDs. Attribute escaping and XML
whitespace are preserved as values; malformed XML characters are refused on
output. The graph-only API refuses these attributes. The CML reaction schema
[defines these attributes](https://intenz.sourceforge.net/intenz-xml/xsdocs/schemas/cmlreact_xsd/elements/reaction.html).
The coordinate-aware API also retains a `conditionList` containing one or more
text-only `scalar` elements with unique condition keys. A nonempty `title`
becomes the key; without a title, a `dictRef` becomes a `{namespace-uri}local`
key. Text and whitespace are preserved as values; multiple unannotated condition
lists are normalized into one on output. Qualified `units`, `dataType`, and
`dictRef` values are retained as namespace URI and local name in
`condition_metadata`; XML prefixes can change on output. The supported names
use explicit, bound prefixes and ASCII XML names; unprefixed, unbound or other
unsupported names refuse. Values remain text and are not validated against a
declared datatype or converted between units. Editing or removing a condition
requires keeping its metadata key in sync. Other attributes or nested content
refuse. The graph-only API rejects conditions. CML's
[conditionList schema](https://intenz.sourceforge.net/intenz-xml/xsdocs/schemas/cmlreact_xsd/elements/conditionList.html)
allows scalar conditions; this adapter covers the subset described above.
Other metadata and condition formats remain unsupported and cause a refusal. The writer checks that generated molecules
retain the represented atom and bond fields; atom maps or stereochemistry that
would be dropped are refused. Atom identifiers and XML layout are normalized.
The reader preserves molecule graphs, not original XML bytes.

See [Open Babel format observations](openbabel-new-format-observations.md) for
the limited interoperability probes and their unresolved results.

Open Babel 3.2.1 CML molecule output for PubChem 3D ethanol (CID 702) and
caffeine (CID 2519) was placed inside hand-built reaction wrappers. Rust
checks the resulting elements, bonds and coordinates against the frozen
PubChem records; Rust, Python and WASM check coordinate roundtrip. This tests
molecule content and atom-order mapping, not Open Babel's reaction writer or
reader. Fixture SHA-256 values are
`d0eb75ad0f9d5fd4948c083e2f0326e78eb3b0df778520a91daa22495b6f34b9`
and `4120a3d0c153a8ae2c02cbd97f9d4e9266231e6e204a9bfde9418c4d59396242`,
respectively.

The `mechanism` wrapper follows the alternative described by the
[Open Babel CML Reaction documentation](https://openbabel.org/docs/FileFormats/CML_Reaction_format.html).
Direct molecule children of reactant/product lists are also accepted, as in
the [ChemAxon CML format documentation](https://docs.chemaxon.com/latest/formats_cml.html).
This describes supported XML shapes, not a general interoperability claim.
The Open Babel 3.2.1 `-irsmi -ocmlr` probe in this environment produced an
empty `moleculeList` with unresolved references; its captured output is a
negative regression fixture (SHA-256
`379430088a0b49e6be2bd39778f09f90a49213c26ebf2f2d4385ef75f4188a6e`).
