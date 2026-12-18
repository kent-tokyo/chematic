# Selecting isotope masses for bounded distributions

`isotope_distribution_checked_with_mass_lookup` lets Rust callers select
the source of isotope masses while retaining the existing grouped-composition
calculation and peak limit. For example, with `chematic-nuclear-data` enabled
as an application dependency:

```rust,ignore
use chematic_chem::isotope_distribution_checked_with_mass_lookup;
use chematic_nuclear_data::evaluated_mass;

let peaks = isotope_distribution_checked_with_mass_lookup(
    &molecule, 0.001, 10_000,
    |element, mass_number| evaluated_mass(element, mass_number)
        .map(|record| record.atomic_mass_u()),
)?;
```

The lookup is used for every natural isotope in the abundance table, every
explicitly labeled atom, and implicit hydrogen. It must return a deterministic,
positive finite mass in u. Missing or invalid masses result in `UnknownIsotope`;
the calculation never falls back to a different source. Callers that do not
want estimated NUBASE masses can inspect `mass_estimated` and
`uncertainty_estimated` and return `None` for those records.

**The natural abundance fractions remain the existing RDKit-compatible
fractions.** Selecting NUBASE2020 changes the mass source, not the abundance
source or the model of terrestrial abundance. Returned peaks do not propagate
the source mass uncertainty. The input evaluation and its estimates have
their own limitations; the NUBASE source and conversion are documented in
[`chematic-nuclear-data`](../../crates/chematic-nuclear-data/README.md).
The existing `isotope_distribution_checked` uses the same mass table as before.
The separately approximated API does not yet accept a mass lookup.

Python callers can request the same source explicitly:

```python
import chematic

peaks = chematic.from_smiles("[52Ca]").isotope_distribution(mass_source="nubase2020")
```

The default is `mass_source="rdkit"`; unknown source names and missing
required masses raise `ValueError`. NUBASE2020 can contain estimated masses,
which this convenience option includes. The calculation continues to use
RDKit-compatible natural abundances and does not propagate mass uncertainty.
