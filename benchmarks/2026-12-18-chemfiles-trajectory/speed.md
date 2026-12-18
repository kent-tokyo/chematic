# Exploratory Python trajectory read timings

This is a small, warm-cache measurement of whole-file reads, not a general
library speed ranking. It uses the previously exposed MDTraj and chemfiles
fixture archives identified in [expanded.md](expanded.md):

| File | Frames | Atoms | Bytes |
| --- | ---: | ---: | ---: |
| MDTraj `test_hoomdxml.dcd` | 21 | 6,600 | 1,665,156 |
| MDTraj `tip3p_300K_1ATM.xtc` | 401 | 774 | 1,126,384 |
| chemfiles `trr/ubiquitin.trr` | 2 | 20,455 | 1,473,000 |

Python 3.13.6 on macOS arm64 used chemfiles 0.10.4, NumPy 2.5.3 and a
**debug-profile** CPython wheel of unreleased Chematic 1.3.9 with SHA-256
`5411a815cb3069e543c3fab1a56569ed56baab7be207163a9219f3e5bba9a249`.
Chemfiles and NumPy are installed binary packages. Each arm opens and reads
the complete file and returns positions as Python lists. Chematic's whole-file
API also constructs dictionaries and other available frame fields; the
chemfiles arm converts positions only. In particular, the TRR file also has
velocity and force blocks. The different build profiles and extra work make
these timings unsuitable for a pure decoder or equivalent-work comparison.

Before timing, both readers warm the filesystem cache, and every position is
compared in angstroms. Frame and atom counts match; the largest absolute
coordinate differences are 0, 2.08e-6 and 0 Å respectively. This does not
validate cells, velocities or forces. Each arm then ran three times, with
alternating order and per-run frame counts and sampled-coordinate checksums.
Medians in seconds were:

| Format | Chematic | chemfiles |
| --- | ---: | ---: |
| DCD | 0.0448 | 0.00988 |
| XTC | 0.1349 | 0.0321 |
| TRR | 0.0444 | 0.00257 |

The process was not CPU-isolated; there are no cold-cache measurements,
confidence intervals, memory measurements, writing benchmarks, or separate
native Rust and C measurements. Timings include Python allocations and file
access, exclude the validation pass, and cover only these three inputs. Full
results, environment and input hashes are in [speed-results.json](speed-results.json).

Reproduce using the pinned packages and separately obtained archives:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python speed.py --runs 3 \
  dcd=/path/to/mdtraj/data/test_hoomdxml.dcd \
  xtc=/path/to/mdtraj/data/tip3p_300K_1ATM.xtc \
  trr=/path/to/chemfiles/tests-data/trr/ubiquitin.trr > speed-results.json
```
