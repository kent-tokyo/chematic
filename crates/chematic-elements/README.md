# chematic-elements

Element property lookups using the shared `chematic_core::Element` type.

`data/pubchem-elements.csv` is a snapshot of the [PubChem periodic table](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV), retrieved 2026-12-18. PubChem is a US National Library of Medicine resource. See [NLM data use](https://www.nlm.nih.gov/databases/download.html) for provenance and use conditions. Individual values can be estimates, may vary with measurement conditions, and should not be treated as universal constants. PubChem distributes data from multiple sources, whose individual terms and provenance should be checked for downstream uses. Atomic radii are van der Waals radii in picometres, and densities are given at 0 °C and 1 atm. The CSV retains PubChem's original text, including predicted electron configurations and expected states.

Generate the Rust table with `python3 scripts/generators/gen_pubchem_elements.py > crates/chematic-elements/src/data.rs`, followed by `rustfmt --edition 2024 crates/chematic-elements/src/data.rs`.

`electron_shells` expands PubChem's electron configuration into electron
counts for principal shells 1–7. The generator checks that each configuration
sums to the element's atomic number. Configurations in the source can be
labeled calculated or predicted; consult `electron_configuration` for that
label. `outer_shell_electrons` counts electrons in the outermost occupied
principal shell and is not a general chemical valence-electron definition,
particularly for transition metals.


`search::search` combines optional period, group, periodic-table block,
PubChem category and minimum Pauling electronegativity filters. Results are
ordered by atomic number. Missing electronegativity never meets a specified
minimum. Block classification uses the La/Ac group-3 layout, assigns Ce–Lu
and Th–Lr to the f block, and treats He as s block. This describes the chosen
table layout rather than the last occupied orbital.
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
