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
