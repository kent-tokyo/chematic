# Evaluated nuclide masses in Python

```python
import chematic

calcium = chematic.evaluated_nuclide_mass(20, 52)
print(calcium["atomic_mass_u"])  # approximately 51.9632136 u
print(calcium["uncertainty_kev"], calcium["mass_estimated"])
```

The lookup takes atomic number (1–118) and mass number (1–65535). It returns
`None` when the evaluation does not contain the requested ground state, and
raises `ValueError` for values outside those ranges. Isomers are not included.
The result contains `mass_number`, `mass_excess_kev`, `uncertainty_kev`,
`mass_estimated`, `uncertainty_estimated`, `atomic_mass_u`, and
`uncertainty_u`. The estimated flags preserve the `#` markers on the respective
NUBASE2020 fields. Conversion to u uses the CODATA 2018 constant used by
AME2020; the converted uncertainty omits uncertainty in that constant.

These values derive from the [NUBASE2020 evaluation](https://doi.org/10.1088/1674-1137/abddae)
and are distributed under CC BY 3.0. Floating-point digits do not imply source
precision. Existing RDKit-compatible mass calculations continue to use their
own table; see the [comparison](https://github.com/kent-tokyo/chematic/blob/main/validation/isotope-nubase-mass-2026-12/README.md)
for differences between the evaluations.
