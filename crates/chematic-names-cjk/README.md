# chematic-names-cjk

Offline Japanese, Chinese and Korean compound names for
[`chematic-resolver`](../chematic-resolver), built from
[Wikidata](https://www.wikidata.org/) labels and aliases of items that carry
a standard InChIKey. Wikidata data is available under CC0 1.0; the code in
this crate is MIT OR Apache-2.0.

Nothing is sent over the network: lookups run against the embedded tables.
The data lives in this separate crate so the default chematic builds stay
the same size. Regenerate it with the `Resolver CJK dictionary refresh`
workflow (`scripts/generators/wikidata_cjk_compound_names.py`).

Coverage is limited to compounds that have a Japanese, Chinese or Korean
label or alias on Wikidata. Han-only names are recorded under the language
of the Wikidata label they came from.
