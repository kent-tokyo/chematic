# Exploratory native sequential trajectory timings

This follows the Python timing in [speed.md](speed.md) with native sequential
readers. Chematic's `trajectory_scale_bench` example was built from commit
`3145a4ab45e1f859ae4bfa92080d56d6985b223b` using Rust 1.100.0 and the
workspace release profile (optimization level 3, LTO). The chemfiles arm is
the accompanying C program, compiled with Apple clang 21.0.0 and `-O3`, linked
to the chemfiles 0.10.4 library distributed in its Python package. That
prebuilt library's SHA-256 is
`057d86c1a7dd096b300757b8c9f9ddb7822d6bb9723bbd4480c8053a20c15286`.
Executable hashes, input hashes, individual measurements and host details are
in [speed-native-results.json](speed-native-results.json).

Each executable opens a file, iterates through its frames, and sums the x
coordinate of the last atom in every frame. Chematic's existing example uses
its bounded format-specific readers; the C program uses chemfiles' trajectory
and frame APIs. Both parse more than that one coordinate, but their internal
validation, allocation, metadata handling, I/O buffering, and library builds
are not guaranteed equivalent. Both receive the expected counts; the Chematic
example verifies it reached EOF after that many frames, while the C program
reads exactly the supplied number and checks each atom count. The independent
[53-file comparison](expanded-current.md) checked complete frame counts and all
positions on these same exposed files. The checksum here is only a sampled
repeatability guard, rounded to 0.001 Å, not a full correctness comparison.

Files were hashed and both readers warmed up before five timed subprocesses
per arm, alternating order. Times include process startup and file opening,
with warm filesystem caches, no CPU isolation and no replication across hosts.
Median wall times on this macOS arm64 host were:

| Fixture | Frames × atoms | Chematic (s) | chemfiles (s) |
| --- | ---: | ---: | ---: |
| MDTraj `test_hoomdxml.dcd` | 21 × 6,600 | 0.00237 | 0.00478 |
| MDTraj `tip3p_300K_1ATM.xtc` | 401 × 774 | 0.00475 | 0.01108 |
| chemfiles `ubiquitin.xtc` | 251 × 20,455 | 0.03640 | 0.15449 |
| chemfiles `ubiquitin.trr` | 2 × 20,455 | 0.00358 | 0.00355 |
| chemfiles `1aki.trr` | 6 × 38,376 | 0.00781 | 0.00729 |

The shortest cases include substantial relative startup overhead. This does
not measure cold storage, writing, memory, other platforms, or general
performance; input sets are small and previously exposed. In particular,
the results do not establish equal treatment of metadata or error conditions.
Source archives and their provenance are recorded in [expanded.md](expanded.md).

Build and reproduce, substituting local archive and library paths:

```sh
cargo build --release -p chematic-trajectory --example trajectory_scale_bench --offline
clang -O3 -Wall -Wextra -Werror speed-native-chemfiles.c \
  /path/to/libchemfiles.dylib -Wl,-rpath,/path/to/library-directory -o /tmp/chemfiles-reader
python speed-native.py --runs 5 --chematic /path/to/trajectory_scale_bench \
  --chemfiles /tmp/chemfiles-reader \
  dcd,21,6600,/path/to/mdtraj/data/test_hoomdxml.dcd \
  xtc,401,774,/path/to/mdtraj/data/tip3p_300K_1ATM.xtc \
  xtc,251,20455,/path/to/chemfiles/tests-data/xtc/ubiquitin.xtc \
  trr,2,20455,/path/to/chemfiles/tests-data/trr/ubiquitin.trr \
  trr,6,38376,/path/to/chemfiles/tests-data/trr/1aki.trr > speed-native-results.json
```
