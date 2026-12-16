# chematic-resolver

Resolve compound identifiers — names in English, Japanese, Chinese or Korean,
CAS registry numbers, SMILES, InChI/InChIKey and PubChem CIDs — to structures
through PubChem PUG REST.

- **Network is opt-in.** The default build has no network code. Enable the
  `http` feature for a rate-limited HTTPS transport, or implement `Transport`
  yourself. Never send confidential names (e.g. unpublished patent compounds)
  to a public service.
- **Ambiguity is reported.** When a name matches several compounds the
  result is `ambiguous` (or `ambiguous_stereo` when they share a skeleton);
  the first hit is never picked silently.
- **Synonyms by language.** PubChem synonyms carry no language tag; the
  language is inferred from the script (Hangul = ko, kana = ja). Han-only
  names cannot be told apart and are returned for both `ja` and `zh`.

```rust,ignore
use chematic_resolver::{http::HttpTransport, Identifier, Lang, PubChem, filter_by_lang};

let pubchem = PubChem::new(HttpTransport::default());
let r = pubchem.resolve(&Identifier::detect("アセチルサリチル酸"))?;
if let Some(c) = r.unique() {
    println!("{} {:?} {:?}", c.cid, c.iupac_name, c.smiles);
    let names = pubchem.synonyms(c.cid)?;
    println!("{:?}", filter_by_lang(&names, Lang::Ko));
}
```

PubChem asks clients to stay under 5 requests per second and 400 per
minute; `HttpTransport` waits at least 250 ms between requests.
