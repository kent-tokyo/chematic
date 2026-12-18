# Expanded trajectory comparison after DCD reader changes

We repeated the 53-fixture comparison described in [expanded.md](expanded.md)
using the same three source archives and `expanded.py`, with a CPython 3.13
development wheel built from commit `712f316ef6c0ba61c2e6ae331f49b7f773c1ec29`
(SHA-256 `412e650450ec261fb91ab111cef7fd39351eb89b5af73e22235e7db9c8a22b03`),
chemfiles 0.10.4 and NumPy 2.5.3 on macOS arm64. The wheel includes changes
from PR #2305. [The results](expanded-current-results.json) identify every
input by hash and record errors and differences. This is the same exposed
fixture set, not an independent holdout.

Both readers returned matching frame counts and position-array shapes on 49
files, totaling 3,494 frames, compared with 46 files and 3,384 frames in the
earlier run. The additional files are a fixed-atom DCD and two 64-bit-record
DCDs, one in each byte order. The common-frame reader explicitly rejects the
four-dimensional DCD rather than silently discard its fourth coordinate;
the native Rust reader can expose that coordinate. Both readers rejected an
empty file and a malformed XTC, and chemfiles rejected one DCD that Chematic
read. This comparison uses common-frame reads and does not test the native
four-dimensional or TRR-specific APIs.

The largest position difference was 0.25 Å for `xtc/large_diff.xtc`, where
intermediate single-precision conversion accounts for the discrepancy, as
documented in the [fixture notes](../../crates/chematic-trajectory/tests/fixtures/chemfiles-fixtures.md).
The largest difference among the other files was 0.0000763 Å. Two XTC files
had different zero/infinite-cell presence representations. The largest cell
Gram matrix difference using automatic DCD interpretation was 9.7167 Å² for
`dcd/triclinic-octane-vectors.dcd`, whose positive CHARMM shape matrix is
ambiguous with angle values. Supplying `charmm-matrix` explicitly gives a
maximum cell Gram difference of 1.43e-14 Å² across 10 frames. Reproduce that
separate check with:

```sh
python explicit-charmm-cell.py /path/to/tests-data/dcd/triclinic-octane-vectors.dcd
```

This checks coordinates and cell geometry only. It does not establish the
correctness of velocities, forces, metadata, writing, speed, streaming memory,
or all files in these formats. Chemfiles can share code ancestry with other
readers, and fixture correctness was not independently established.
