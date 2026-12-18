# chematic-elements

Element property lookups using the shared `chematic_core::Element` type.

`data/pubchem-elements.csv` is a snapshot of the [PubChem periodic table](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV), retrieved 2026-12-18. PubChem is a US National Library of Medicine resource. See [PubChem data use](https://pubchem.ncbi.nlm.nih.gov/docs/copyright) for provenance and use conditions. Individual values can be estimates, may vary with measurement conditions, and should not be treated as universal constants. The CSV retains PubChem's original text, including predicted electron configurations and expected states.

Generate the Rust table with `python3 scripts/generators/gen_pubchem_elements.py > crates/chematic-elements/src/data.rs`, followed by `rustfmt --edition 2024 crates/chematic-elements/src/data.rs`.
