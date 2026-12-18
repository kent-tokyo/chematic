# Element-library comparison: 118 elements

This is a version-pinned **field and value comparison**, not a claim that the
libraries' data are independent or that matching values are experimentally
correct. `results.json` records every element, including missing values; the
comparison code is in `src/main.rs` and package versions are fixed in
`Cargo.lock`. It was run against the `chematic-elements` development state at
commit `f886fa73fa372e291bd595c8ca7c7fffda004807` with the group-style
valence API added, Rust `mendeleev` 0.8.4,
and `elements_rs` 0.2.9. This is not the unrelated Python `mendeleev` package.
The Chematic PubChem CSV SHA-256 was
`c1354b71e83eeb7909dc6989c102284fc3a60b27f4d9405f1e5b3f9afd5bf1be`.

Run from the repository root at the descendant that adds the group-style API,
provided its element source is unchanged:

```sh
cargo run --locked --manifest-path validation/element-competitor-2026-12/Cargo.toml \
  > /tmp/chematic-element-comparison.json
cmp /tmp/chematic-element-comparison.json validation/element-competitor-2026-12/results.json
```

The first run requires the pinned crates to be available. The lockfile pins
their transitive dependencies. Rows are aligned by atomic number and the
program asserts that both comparison tables contain exactly 118 entries in
that order. Numeric equality below is exact equality of returned floating-point
values, not a scientifically meaningful tolerance.

## Field coverage in the compared APIs

| Field | Chematic at tested state | mendeleev 0.8.4 | elements_rs 0.2.9 |
| --- | --- | --- | --- |
| Atomic number, symbol, name | Yes | Yes | Yes |
| Group, period | Yes | Yes | Not compared |
| Electron configuration | Source text and shell counts | Structured configuration | Structured orbitals |
| Valence electrons | Outermost shell and a separate group-style descriptor | Configuration exposes subshells | Group-style descriptor |
| Pauling electronegativity | Optional | Not in inspected API | Optional |
| First ionization energy and electron affinity | Optional, eV | Optional, eV | Not in inspected element API |
| Melting point, boiling point, density | Optional | Optional | Not in inspected element API |
| Radii | PubChem van der Waals radius, pm | Empirical atomic radius, pm | Source-specific radii |
| Isotope masses, abundance, half-life | Separate work is in progress; not tested here | Isotope metadata | Isotope metadata |

The last row does not assess any other Chematic PR. The two radius columns
have different definitions and are intentionally not compared numerically.
Field presence is not equivalent to complete coverage of all 118 elements.

## Results

Symbols match across all three. Names differ only for aluminum/aluminium and
cesium/caesium. Chematic and mendeleev agree on period and group for all 118,
including absent group values. For common numerical properties:

| Field | Libraries | Both present | Exactly equal | Missing-value differences |
| --- | --- | ---: | ---: | ---: |
| Pauling electronegativity | Chematic / elements_rs | 94 | 94 | 1 |
| Electron affinity | Chematic / mendeleev | 57 | 57 | 0 |
| Ionization energy | Chematic / mendeleev | 102 | 102 | 0 |
| Density | Chematic / mendeleev | 96 | 96 | 0 |
| Melting point | Chematic / mendeleev | 101 | 13 | 2 |
| Boiling point | Chematic / mendeleev | 88 | 5 | 5 |

Lawrencium is the electronegativity missing-value difference: the Chematic
snapshot has 1.3, while elements_rs returns `None`. The comparison alone does
not determine which value or missing-data policy is preferable.

Melting points differ in 88 of the 101 elements with both values; 64 of these
differences are at most 0.151 K. Boiling points differ in 83 of the 88 with
both values; 62 of these differences are at most 0.151 K. Different rounding
or source precision is plausible for small differences, but not established
for every row. The full values and all missing cases are retained in JSON.

There are also substantive definition differences. The mendeleev source labels
its sulfur value 368.35 K as rhombic; [NIST's sulfur phase diagram](https://srd.nist.gov/NSRDS/NSRDS-NBS61-II.pdf#page=192)
places the rhombic-to-monoclinic solid transition around 95 °C and monoclinic
melting around 115 °C. The Chematic snapshot returns 388.36 K. For tin,
mendeleev labels its 286.35 K value gray; [PubChem's tin record](https://pubchem.ncbi.nlm.nih.gov/compound/Tin-atom)
separately lists a 13.2 °C solid transition and a 231.9 °C melting point,
near Chematic's 505.08 K value. These examples show why a number called a
melting point cannot be compared safely without phase and conditions. They do
not resolve every phase or source discrepancy in the table.

Chematic's group-style descriptor matches elements_rs's group-style valence
count for all 118 elements, as asserted by the comparison program. This is a
comparison of conventions, not independent validation of the electrons in a
particular molecule or a ground-state configuration calculation.

Chematic's outer-shell count differs from elements_rs's group-style valence
count for 68 elements; these are different definitions, not 68 proven errors.
For example, iron is 2 versus 8. Do not present an outer-shell count as the
general valence-electron count for transition or f-block elements.

## Provenance and limits

`mendeleev` [documents PubChem as the source](https://docs.rs/crate/mendeleev/0.8.4/source/README.md)
for its density, electron-affinity and ionization-energy data. The agreement
on those properties therefore cannot be treated as independent validation of
the Chematic PubChem snapshot. mendeleev attributes other properties to the
Python mendeleev 1.0.0 data. The present comparison does not trace every value
to its original experiment, independently validate all differences, measure
runtime or memory, or compare isotope coverage and values. Those remain open.
