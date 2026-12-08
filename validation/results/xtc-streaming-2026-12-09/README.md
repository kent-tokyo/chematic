# XTC streaming read measurement

On 2026-12-09, source `c0504794a8ae70e89f3aca2480ad47d314af3c32` was
built with Rust 1.100.0 in release mode on an Apple M4, macOS 27.0.1 arm64.
The checked-in example generated deterministic XTC trajectories with 1,000
atoms per frame, fixed coordinates and a fixed orthogonal cell; it then read
them sequentially using a buffered reader without retaining previous frames.
The XTC writer uses absolute-coordinate bit packing in this workload. These are
synthetic files produced by this implementation, not external GROMACS files.

| Frames | Bytes | Wall time | Maximum RSS | Position checksum |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 4,468,000 | 0.03 s | 1,884,160 bytes | 12,990.000 |
| 20,000 | 89,360,000 | 0.69 s | 1,884,160 bytes | 259,800.000 |

`/usr/bin/time -l` reported zero block input operations for both measurements;
the recently generated files were cached. These single runs measure a warm,
synthetic decode path and do not establish cold-disk throughput, distribution
across runs, external-format correctness, or general memory behavior. The
larger run corresponds to approximately 129.5 MB/s of encoded input using the
reported rounded wall time. Different coordinates and compression choices can
change the result.

Input SHA-256: small
`9ed82e3d516ff72861cb30179313593e5a70f5c8857229ae7d7a07dff587a4ba`;
large `08b003f5cfea911ed67bcaceb6bbbd88f322f589f8897d58e468a63c94b7537d`.
The binary files are reproducible and are not committed.

```sh
cargo build -p chematic-trajectory --example xtc_stream_bench --release --locked
xtc_bench_bin=target/release/examples/xtc_stream_bench
"$xtc_bench_bin" write /tmp/small.xtc 1000 1000
"$xtc_bench_bin" write /tmp/large.xtc 20000 1000
/usr/bin/time -l "$xtc_bench_bin" read /tmp/small.xtc 1000 1000
/usr/bin/time -l "$xtc_bench_bin" read /tmp/large.xtc 20000 1000
```
