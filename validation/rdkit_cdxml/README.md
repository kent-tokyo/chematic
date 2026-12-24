# RDKit ChemDraw CDXML corpus

ChemDraw-saved `.cdxml` files copied unchanged from RDKit's
`Code/GraphMol/test_data/CDXML` (commit `0618b7055a6a42522b84d1acb1fd9f19f20b2ada`),
under RDKit's BSD 3-Clause license (see `LICENSE-RDKIT`).

`chemdraw_template1.cdxml` covers the template-library shapes, and
`chemdraw_template5.cdxml` is kept for its `G` label. The other
`chemdraw_template*.cdxml` files (about 1.1 MB) are left out.
`bad-*.cdxml` and `malformed.cdxml` are intentionally invalid in RDKit's suite.

`expected_smiles.json` holds the expected SMILES RDKit's own
`cdxml_parser_catch.cpp` asserts for a subset of these files. The tests compare
them after canonicalizing both sides with chematic, so they check structure and
stereo, not RDKit's SMILES spelling.

Used by `crates/chematic-mol/tests/cdxml_rdkit_corpus.rs` (issues #1316,
#1317, #1319 and #2462).
