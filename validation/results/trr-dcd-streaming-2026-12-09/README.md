# TRR and DCD streaming reads, 2026-12-09

Measured on a macOS 27.0.1 arm64 host with Rust 1.100.0, using release
example source commit `3be72b14` on the integration branch. Each file contains
1,000 atoms in repeated synthetic position-only frames, with no cell, velocity
or force blocks. TRR coordinates are single precision; DCD uses the supported
little-endian format. The program checks the decoded atom and frame counts and
prints a coordinate checksum. The input was warmed immediately before three
measured reads. The table shows the median elapsed time and maximum child RSS
across those reads, obtained with `wait4`; `results.json` contains each run and
file SHA-256.

| Format | Frames | File bytes | Median seconds | Maximum RSS bytes |
| --- | ---: | ---: | ---: | ---: |
| TRR | 1,000 | 12,084,000 | 0.01521 | 1,884,160 |
| TRR | 20,000 | 241,680,000 | 0.26854 | 1,884,160 |
| DCD | 1,000 | 12,024,196 | 0.00512 | 1,900,544 |
| DCD | 20,000 | 240,480,196 | 0.06300 | 1,900,544 |

These are fixed-host warm-cache observations, not cold-storage throughput,
format parity, broad performance rankings, or a proof of bounded memory for
all inputs. The files were produced by chematic itself; independent format
compatibility is covered separately by the format PRs. Process RSS includes
runtime overhead and excludes the filesystem cache. Very short read timings
are sensitive to scheduling.

Reproduce on macOS with the same source and toolchain, allowing approximately
500 MB of temporary disk space:

```sh
cargo build -p chematic-trajectory --example binary_stream_bench --release --locked
mkdir -p /tmp/chematic-stream-data
for format in trr dcd; do
  for frames in 1000 20000; do
    target/release/examples/binary_stream_bench write "$format" \
      "/tmp/chematic-stream-data/$format-$frames.bin" "$frames" 1000
  done
done
python3 scripts/validation/measure_binary_streaming.py \
  --executable target/release/examples/binary_stream_bench \
  --input-dir /tmp/chematic-stream-data --output /tmp/stream-results.json
```
