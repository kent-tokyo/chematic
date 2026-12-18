# chemfiles trajectory fixtures

`chemfiles-large-diff.xtc` and `chemfiles-charmm-matrix.dcd` are respectively
`xtc/large_diff.xtc` and `dcd/triclinic-octane-vectors.dcd` from
[chemfiles/tests-data](https://github.com/chemfiles/tests-data/tree/1bad409f515c7da958ac8a372b525941b9f4e3c2)
commit `1bad409f515c7da958ac8a372b525941b9f4e3c2`. The source repository's
README states that its files are CC0.

The XTC file exercises large coordinate deltas. Its first frame stores an
integer maximum of 1,677,721,600 with a precision of 1,000 per nanometer.
The tenth atom has that maximum as its x coordinate, giving 16,777,216 Å.
Chemfiles 0.10.4 and MDTraj 1.11.2 return 16,777,216.25 Å after an
intermediate single-precision nanometer conversion. This difference is not
evidence that Chematic's integer-to-double conversion is wrong.

The DCD file uses a CHARMM symmetric cell matrix. Chemfiles 0.10.4 yields
the Gram matrix in the regression test. The default and `auto` heuristics
cannot identify every ambiguous cell encoding from its six numeric values.
Set `dcd_cell_angles="charmm-matrix"` when the producing code uses this
convention. Compare Gram matrices because equivalent cells can be rotated.
