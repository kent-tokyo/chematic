The `chemfiles-fixed-atoms.dcd` fixture is `dcd/fixed-atoms.dcd` from
[chemfiles/tests-data](https://github.com/chemfiles/tests-data/tree/1bad409f515c7da958ac8a372b525941b9f4e3c2),
commit `1bad409f515c7da958ac8a372b525941b9f4e3c2`. Its repository states CC0.
The file contains 10 frames of 12 atoms, six of which are fixed. The JSON
coordinates were extracted with chemfiles 0.10.4 while retaining each Frame
object until its NumPy positions had been copied to a Python list.

The two `-64-*.dcd` fixtures were derived from this file by widening each
Fortran record marker to eight bytes; the big-endian variant also swaps each
numeric four-byte header, index, and coordinate field, leaving title text
unchanged. Chemfiles 0.10.4 independently read all three variants with identical
coordinates for every atom and frame.
