# chematic-names-en

Offline English compound names, trivial names included (`aspirin`,
`caffeine`, `L-alanine`), for [`chematic-resolver`](../chematic-resolver).
They are [Wikidata](https://www.wikidata.org/) labels and aliases of items
that carry a standard InChIKey and have an English Wikipedia article.
The two compressed tables take about 1.8 MB.
Wikidata data is available under CC0 1.0; the code in this crate is MIT OR
Apache-2.0.

Nothing is sent over the network, and the name parser (`parse_name`,
`name_to_mol`) never consults the table: looking a name up here is a separate,
explicit step (feature `en-names` of `chematic-resolver`, then
`Dictionary::english()`). A name shared by several compounds returns all of
them. Regenerate the data with the `Resolver English dictionary refresh`
workflow.
