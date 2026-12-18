`chemfiles-4d-dynamic.dcd` is `dcd/4d-dynamic.dcd` from
[chemfiles/tests-data](https://github.com/chemfiles/tests-data/tree/1bad409f515c7da958ac8a372b525941b9f4e3c2),
commit `1bad409f515c7da958ac8a372b525941b9f4e3c2`. The source repository states
CC0 for its fixtures. The file has five frames with 27 atoms each.

The JSON's first three coordinates were extracted using chemfiles 0.10.4,
keeping each Frame alive while copying its positions. The fourth coordinate was
extracted independently from each fourth little-endian f32 record with Python's
`struct.unpack`. The two 64-bit variants are derived from the original by
widening Fortran record markers and, for big endian, swapping the numeric header,
atom-count and coordinate words. They are not independent trajectories.
