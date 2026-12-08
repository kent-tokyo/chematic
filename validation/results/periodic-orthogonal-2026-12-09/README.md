# Diagonal-cell minimum-image microbenchmark

Measured on one macOS arm64 host using `rustc 1.100.0 (0ef1bc386 2026-11-09)`
and `cargo run --release -p chematic-trajectory --example periodic_probe
--locked --offline`. Each observation calls `minimum_image` 200,000 times on
fixed deterministic points and computes a sum plus an FNV-style hash of every
returned floating-point component. There are five sequential observations per
cell. This is a single-process microbenchmark, not an RDF throughput, memory,
real-trajectory or cross-platform benchmark. CPU scheduling and warmup are not
controlled; baseline and optimized arms were run sequentially.

The baseline is the exact `periodic.rs` from commit
`8ca8f77e4dc00a5ec712807848f72c3a6e6e35e9` (SHA-256
`75056f7aa4d2882e34d6a80d0ffd1bf3c8cf04413b969246f4595f8ca4986112`). The
candidate's `periodic.rs` SHA-256 is
`fc3d2aa6ee8163591c2ab0cd26656cd5ce35ff9ad2874bc7c574be7f1af20f5b`.
The same benchmark source was copied into each source tree; its SHA-256 is
`89645f1be22046944d0cc99474623387355d4013043279c0dccbbe1f885d1213`.
Raw nanosecond observations are in `baseline.txt` and `optimized.txt`.

| Cell | Baseline median | Candidate median | Ratio baseline / candidate |
| --- | ---: | ---: | ---: |
| Diagonal 21×23×25 Å | 33.566 ms | 9.693 ms | 3.46 |
| Skewed triclinic | 34.649 ms | 34.574 ms | 1.00 |

The 200,000 returned vectors produced identical recorded component hashes for
each corresponding cell and arm. A hash is a compact regression signal, not
a proof of equality for all inputs. Independent image enumeration in the Rust
tests covers negative axes, half-cell boundaries and the existing search limit;
triclinic behavior stays on the original search path.

To repeat, run the example at the candidate, and run the same example source at
the pinned baseline commit. Use identical compiler, target, release profile and
host. Compare all repetitions rather than treating the single measured ratio
as a general speed claim.

## RDF integration measurement

As a separate follow-up, the `rdf/` fixture measures the real `RdfAccumulator`
on a **temporary combined integration tree**, commit
`56d6d9268e587bc31df2eecf1f3f9c5c1c6edcff` (#1812), before and after replacing
only its `periodic.rs` with the candidate file identified above. The temporary
snapshot contains pending trajectory changes; it is not a release or a
suggestion to merge that snapshot into main. The example source has SHA-256
`60d7048d34d6f253f481c29f90d33f101a34604d2ebfa18628741003a46b7cbb`.

The fixed synthetic frame has 600 atoms, both selections include all atoms,
359,400 ordered non-self pairs, cutoff 15 Å and 50 bins. Five sequential
single-frame `push` timings were measured per cell. Each arm independently
computed the same count totals and FNV-style hash over every histogram count,
RDF value and coordination value. The test covers this fixture only; an FNV
hash is not a proof of identical output for arbitrary coordinates.

| Cell | Baseline median | Candidate median | Ratio | Count / output hash |
| --- | ---: | ---: | ---: | --- |
| Diagonal 40×40×40 Å | 71.272 ms | 15.095 ms | 4.72 | 79008 / `33e57c84bf76345a` |
| Triclinic | 71.404 ms | 71.179 ms | 1.00 | 78270 / `8d894b7476a6af3a` |

Raw observations are in `rdf/baseline.txt` and `rdf/optimized.txt`. The compiler
and host are as above; runs are sequential, not randomized, and no physical
trajectory or memory measurement is claimed. Existing RDF and trajectory
analysis test targets passed on the combined snapshot with the candidate file.
To reproduce, check out the stated temporary snapshot in an isolated worktree,
copy `rdf/rdf_probe.rs` into `crates/chematic-trajectory/examples/`, and run
`cargo run --release -p chematic-trajectory --example rdf_probe --locked
--offline` before and after substituting the candidate `periodic.rs`. Do not
use the temporary integration snapshot as an integration shortcut.
