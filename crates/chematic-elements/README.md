# chematic-elements

Element property lookups using the shared `chematic_core::Element` type.

`data/pubchem-elements.csv` is a snapshot of the [PubChem periodic table](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV), retrieved 2026-12-18. PubChem is a US National Library of Medicine resource. See [NLM data use](https://www.nlm.nih.gov/databases/download.html) for provenance and use conditions. Individual values can be estimates, may vary with measurement conditions, and should not be treated as universal constants. PubChem distributes data from multiple sources, whose individual terms and provenance should be checked for downstream uses. Atomic radii are van der Waals radii in picometres, and densities are given at 0 °C and 1 atm. The CSV retains PubChem's original text, including predicted electron configurations and expected states.

Generate the Rust table with `python3 scripts/generators/gen_pubchem_elements.py > crates/chematic-elements/src/data.rs`, followed by `rustfmt --edition 2024 crates/chematic-elements/src/data.rs`.

`provenance::field_metadata` returns the CSV column, units, and snapshot source
for each property. `provenance::PUBCHEM_PERIODIC_TABLE` includes the retrieval
date and the bundled CSV's SHA-256. This identifies the immediate data source,
not the original experiment, individual value's certainty, or its downstream
reuse terms. Consult the source for those details.

```rust
use chematic_elements::provenance::{field_metadata, PropertyField};
let metadata = field_metadata(PropertyField::AtomicRadius);
assert_eq!(metadata.unit, Some("pm"));
assert_eq!(metadata.definition, "van der Waals radius");
assert_eq!(metadata.source.name, "PubChem Periodic Table");
```
