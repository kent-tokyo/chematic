# RDKit-compatible isotope masses compared with NUBASE2020

This source-data audit compares every entry in Chematic's 3,111-entry
RDKit-compatible isotope mass table to the ground-state mass excess in the
checked-in [NUBASE2020 evaluation](https://iopscience.iop.org/article/10.1088/1674-1137/abddae).
NUBASE2020 adopts its mass excesses from AME2020; this is a comparison with a
later evaluation, not a set of statistically independent measurements.
The data and its citation are included in the parent PR #2295.

The script matches atomic number and mass number, excludes the free neutron
and excited states, and converts each mass excess to atomic mass as
`A + excess_keV / 931494.10242`. This conversion uses the CODATA 2018
constant used by [AME2020](https://zgwlc.xml-journal.net/article/doi/10.1088/1674-1137/abddb0).
Masses and uncertainties marked `#` in either NUBASE field are classified as
estimated; the other group means only that neither field has that marker.
The results include the original mass excess and uncertainty, converted value,
per-nuclide difference, both input hashes, and unmatched keys. Values and
differences retain floating-point precision for reproducibility, not an
assertion of that many scientifically significant digits.

| Comparison | Count | Difference above 0.0001 u | Difference above 0.001 u | Maximum absolute difference |
| --- | ---: | ---: | ---: | ---: |
| All shared entries | 3,111 | 857 | 116 | 0.00399011 u |
| Neither field marked estimated | 2,502 | 428 | 33 | 0.00188638 u |
| Mass or uncertainty marked estimated | 609 | 429 | 83 | 0.00399011 u |

All Chematic keys are present; NUBASE also has 446 ground-state entries not
in this table. The largest unmarked difference is calcium-52: Chematic reports
51.9651 u and the NUBASE mass excess converts to 51.963213616 u. The latter
agrees with the directly tabulated AME2020 value of 51.9632136 u in its
[mass table](https://iopscience.iop.org/article/10.1088/1674-1137/abddaf/pdf#page=16).
Carbon-12 converts to exactly 12 u; hydrogen-1 converts to 1.007825031898 u.
The largest overall difference is boron-6, whose NUBASE mass is marked as
estimated. These thresholds describe observed differences only; they are not
acceptance criteria and do not incorporate the uncertainties of both sources.

The RDKit-compatible table is deliberately unchanged: replacing its entries
would alter existing descriptors and isotope calculations. This comparison
does not establish the accuracy of natural abundances, isotope-distribution
algorithms, published artifacts, or the scientific fitness of either source
for a particular use. An evaluated-mass API with explicit provenance remains
separate work.

Reproduce from this branch with Python 3:

```sh
python3 validation/isotope-nubase-mass-2026-12/compare.py > /tmp/isotope-nubase.json
cmp /tmp/isotope-nubase.json validation/isotope-nubase-mass-2026-12/results.json
```
