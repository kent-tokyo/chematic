# Isotope mass catalogue

The isotope catalogue lists nuclide masses and, where the source reports a
positive terrestrial natural abundance, their representative abundance
fractions. Data are derived from the RDKit 2025.09.3 tables. An absent
abundance does **not** mean that a nuclide is unstable or has zero natural
abundance. The catalogue does not provide nuclear stability or half-lives.

```python
import chematic

for mass_number, mass_da, abundance in chematic.isotope_catalog(6):
    if abundance is not None:
        print(mass_number, mass_da, abundance)
```

```javascript
import init, { isotope_catalog_json } from '@kent-tokyo/chematic';
await init();
const isotopes = JSON.parse(isotope_catalog_json(6));
// Each row is [massNumber, massDa, naturalAbundanceOrNull].
```

The input is an atomic number from 1 through 118. Records are ordered by mass
number. A missing abundance is returned as `None` in Python and `null` in JSON.
Isotopic composition depends on the sample, and the representative values
should not be interpreted as a measurement of a particular specimen.
