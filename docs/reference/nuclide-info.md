# Nuclide mass and lifetime lookup

`nuclide_info` joins the RDKit 2025.09.3 mass and representative natural
abundance tables to the NUBASE2020 ground-state lifetime evaluation by atomic
number and mass number. The result is sorted and includes entries found in
either source. A missing mass, abundance, or lifetime is `None`/`null`, not
zero. NUBASE's `stable` means stable in that evaluation, not proven absolutely
stable. Isomers are not included, and a newer NUBASE2026 evaluation exists.

```python
import chematic
carbon = chematic.nuclide_info(6)
c12 = next(item for item in carbon if item['mass_number'] == 12)
print(c12['mass_da'], c12['natural_abundance'], c12['lifetime'])
```

```javascript
import init, { nuclide_info_json } from '@kent-tokyo/chematic';
await init();
const carbon = JSON.parse(nuclide_info_json(6));
console.log(carbon.find(row => row.mass_number === 12));
```

The lifetime object retains the source's `value`, `unit`, and `uncertainty`
strings so bounds and estimated values are not silently changed into exact
numbers. Its `kind` is `stable`, `particle_unstable`, `reported`, or `unknown`.

Lifetime source: F. G. Kondev, M. Wang, W. J. Huang, S. Naimi and G. Audi,
“The NUBASE2020 evaluation of nuclear physics properties”, *Chinese Physics C*
45 (2021) 030001, [doi:10.1088/1674-1137/abddae](https://doi.org/10.1088/1674-1137/abddae),
[CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). This implementation
extracts ground-state half-life fields and sorts them by element and mass number.
