# Approximate isotope distributions

`isotope_distribution_approximate` is a separate, explicitly approximate Rust
API for neutral isotope mass distributions. It includes implicit hydrogens,
uses tabulated masses for explicit isotopes, and reports unavailable natural
abundances or isotope masses instead of inventing values. It does not calculate
m/z, ionization, instrument response, or sample-specific abundances.

```rust
use chematic_chem::{isotope_distribution_approximate, ApproximateIsotopeOptions};
let mol = chematic_smiles::parse("CCO").expect("valid SMILES");
let result = isotope_distribution_approximate(&mol, ApproximateIsotopeOptions {
    bin_width_da: 0.001,
    max_discarded_probability: 1e-6,
    max_peaks: 512,
    max_intermediate_peaks: 4096,
    max_interactions: 1_000_000,
}).expect("limits admit this example");
for peak in result.peaks {
    println!("{} Da: {}", peak.mass_da, peak.relative_intensity);
}
```

Applications can match the error variants directly. In particular, `ToleranceExceeded` means the peak limit
could not be met within the remaining probability budget; `ResourceLimit`
means a temporary product or interaction limit was reached. Neither returns a
partial spectrum.

At each atom the algorithm convolves the retained distribution, groups products
into fixed absolute-mass bins and replaces each bin with its weighted centroid.
Low-probability bins are removed within the cumulative pruning budget; the
result reports their estimated total probability and retained probability.
Element abundance fractions are normalized to sum to one for this accounting.
Output intensities are relative to the largest retained peak; absolute retained
probabilities are supplied separately.

Repeated binning can change peak assignments even when no probability is pruned.
The reported `mass_error_bound_da` is a conservative bound for retained paths
in exact arithmetic: number of naturally distributed atoms times bin width.
It does not bound the effect of missing peaks, floating-point rounding or
underflow. The probability accounting is also floating-point, not a certified
error bound; probabilities too small to represent may underflow to zero. Do not
interpret the requested probability budget as a bound on individual peak
intensities or on the difference from experimental spectra. The checked API
remains available when this approximation is unsuitable.

Python exposes the same calculation on a molecule:

```python
import chematic
result = chematic.from_smiles("CCO").isotope_distribution_approximate(
    bin_width_da=0.001, max_discarded_probability=1e-6,
    max_peaks=512, max_intermediate_peaks=4096, max_interactions=1_000_000,
)
print(result["peaks"], result["discarded_probability"])
```

WebAssembly exposes `mol.isotope_distribution_approximate_json(binWidthDa,
maxDiscardedProbability, maxPeaks, maxIntermediatePeaks, maxInteractions)`.
It returns the same field names as Python in a JSON string. Browser calls may
request at most 10,000 retained peaks, 100,000 intermediate products and
5,000,000 interactions; malformed requests or an exceeded limit throw. Both
interfaces retain the floating-point and repeated-binning qualifications above.
