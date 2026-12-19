# Selecting isotope masses for bounded distributions

`isotope_distribution_checked_with_mass_lookup` lets Rust callers select
the source of isotope masses while retaining the existing grouped-composition
calculation and peak limit. For example, with `chematic-nuclear-data` enabled
as an application dependency:

```rust,ignore
use chematic_chem::isotope_distribution_checked_with_mass_lookups;
use chematic_nuclear_data::{evaluated_mass, natural_evaluated_mass};

let peaks = isotope_distribution_checked_with_mass_lookups(
    &molecule, 0.001, 10_000,
    |element, mass_number| natural_evaluated_mass(element, mass_number)
        .map(|record| record.atomic_mass_u()),
    |element, mass_number| evaluated_mass(element, mass_number)
        .map(|record| record.atomic_mass_u()),
)?;
```

The two-lookup API separates natural isotopes (including implicit hydrogen)
from explicitly labeled atoms. The single-lookup API uses the same function
for both. Each lookup must return a deterministic,
positive finite mass in u. Missing or invalid masses result in `UnknownIsotope`;
the calculation never falls back to a different source. Callers that do not
want estimated NUBASE masses can inspect `mass_estimated` and
`uncertainty_estimated` and return `None` for those records.

**The natural abundance fractions remain the existing RDKit-compatible
fractions.** Selecting NUBASE2020 changes the mass source, not the abundance
source or the model of terrestrial abundance. Returned peaks do not propagate
the source mass uncertainty. The input evaluation and its estimates have
their own limitations; the NUBASE source and conversion are documented in
[`chematic-nuclear-data`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-nuclear-data/README.md).
The existing `isotope_distribution_checked` uses the same mass table as before.
The separately approximated calculation also accepts the lookup through
`isotope_distribution_approximate_with_mass_lookup`; its binning, pruning,
and work limits remain in effect. Its existing default API remains unchanged.

Python exposes the same choice on `mol.isotope_distribution` and
`mol.isotope_distribution_approximate` using the keyword
`mass_source="nubase2020"`. Estimated source masses are
included, natural abundance remains RDKit-compatible, and uncertainty is not
propagated into the resulting peaks or probability accounting.

Natural Ta-180 is the long-lived Ta-180m isomer. The natural NUBASE lookup uses
its mass excess; the ground-state lookup uses Ta-180's different ground-state
mass. An explicit `[180Ta]` label selects the ground state in this API because
the label does not encode a nuclear isomer. The approximate API offers the
same separation via `isotope_distribution_approximate_with_mass_lookups`.
