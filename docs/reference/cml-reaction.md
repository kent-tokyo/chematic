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

Every represented atom requires an `elementType`, and each bond's `atomRefs2`
must name exactly two atoms. Missing elements and extra bond references are
rejected instead of being interpreted as carbon or partially discarded.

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

For the graph-only subset, `write_rxn_document` can write a parsed CML
document as RXN V2000. RXN cannot carry CML conditions, non-unit coefficients,
agents, or CML identifiers. The RXN reader assigns `Derived` origins to the
new document, whereas the CML writer requires `Authored` origins because CML
has no field for that distinction. To convert an RXN document back to CML,
the caller must explicitly set the step and component origins to `Authored`,
acknowledging that the origin is not preserved. The fixed ethanol/water
roundtrip in `cml_reaction_contract.rs` checks role order and graphs; CML
rewriting makes the implied hydrogen counts explicit in its SMILES. This test
does not establish general interchange for stereochemistry or metadata.

For example, with an RXN V2000 string `rxn_text`, Python can explicitly opt
into dropping the derived-origin distinction before writing CML:

```python
import json
import chematic

document = json.loads(chematic.from_rxn_document_json(rxn_text))
step = document["steps"][0]
step["origin"] = "authored"
for component in step["components"]:
    component["origin"] = "authored"
cml_text = chematic.write_cml_reaction(document)
```

The reverse direction uses `chematic.to_rxn_document_json(json.dumps(document))`
with a graph-only CML document. The RXN writer rejects fields such as agents,
conditions and non-unit coefficients that it cannot represent.

`write_cml_reaction_direct` emits molecules directly in the reactant and product
lists under `<cml><reaction>`. It rejects agents and coefficients other than one,
in addition to the graph-only API's metadata and stereo-loss restrictions. This
layout is available in Rust and Python; WASM exposes the `_json` counterpart.

Three graph-only fixtures generated by Indigo 1.46.0 were parsed by chematic,
written with this direct layout, and read again by Indigo. Reactant and product
canonical component SMILES matched for `CCO.O>>CC=O`, benzene identity and ammonium identity;
see the [recorded probe](indigo-cml-graph-probes.json) and
`tools/format_audit/probe_indigo_cml.py`. The fixtures' SHA-256 values are
`9ce4fee033acbbf5423640844496b30360acc8630e3714cffc150118c9f1fbd4`,
`bc289c8c525259b50fc2c4aef63a289e1ca2d43284cac35e0e8a3de874831ae6`, and
`2c0aae62096e5675d3951b5db96148327122236a0a76c82aa4f50d368b87a2e2`,
respectively. These three cases do not verify coordinates, metadata, agents,
coefficients or stereochemistry.

See [Open Babel format observations](openbabel-new-format-observations.md) for
the separate, unresolved Open Babel CML Reaction probes.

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

The coordinate-aware document also distinguishes agent components read from
`<spectatorList>` using `spectator_component_ids`. Other agents come from
`<substanceList>`; writing preserves their order and list distinction. IDs must
be unique and refer to agent components. The graph-only API rejects spectator
lists because its document cannot retain this distinction. An Indigo 1.46.0
fixture for `CCO>O>CC=O` (SHA-256
`057b379dbd32e8adce6842930ac0ec75ca75bfa980912c18f88ec6321de308d9`)
verifies reading its direct spectator molecule. `write_cml_reaction_geometry_direct`
(and its Python and WASM counterparts) outputs direct molecule children and
allows agents explicitly identified as spectators; it rejects other agents and
non-unit coefficients. Indigo reread the direct output with matching canonical
reactant, product and catalyst SMILES for this fixture. This check does not cover
coordinates, conditions, reaction metadata, arbitrary substances or stereochemistry.
Indigo reading chematic's wrapped spectator output is not established.
