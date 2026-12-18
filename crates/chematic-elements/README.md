# chematic-elements

Element property lookups using the shared `chematic_core::Element` type.

`data/pubchem-elements.csv` is a snapshot of the [PubChem periodic table](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV), retrieved 2026-12-18. PubChem is a US National Library of Medicine resource. See [NLM data use](https://www.nlm.nih.gov/databases/download.html) for provenance and use conditions. Individual values can be estimates, may vary with measurement conditions, and should not be treated as universal constants. PubChem distributes data from multiple sources, whose individual terms and provenance should be checked for downstream uses. Atomic radii are van der Waals radii in picometres, and densities are given at 0 °C and 1 atm. The CSV retains PubChem's original text, including predicted electron configurations and expected states.

Generate the Rust table with `python3 scripts/generators/gen_pubchem_elements.py > crates/chematic-elements/src/data.rs`, followed by `rustfmt --edition 2024 crates/chematic-elements/src/data.rs`.

`search::search` combines optional period, group, periodic-table block,
PubChem category and minimum Pauling electronegativity filters. Results are
ordered by atomic number. Missing electronegativity never meets a specified
minimum. Block classification uses the La/Ac group-3 layout, assigns Ce–Lu
and Th–Lr to the f block, and treats He as s block. This describes the chosen
table layout rather than the last occupied orbital.
