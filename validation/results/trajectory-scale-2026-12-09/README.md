# Large trajectory reads, cold and warm cache (2026-12-09)

This record replaces the earlier synthetic, warm-cache-only XTC/TRR/DCD
observations ([XTC](../xtc-streaming-2026-12-09/README.md),
[TRR/DCD](../trr-dcd-streaming-2026-12-09/README.md)) with larger files whose
coordinates move every frame, cold-cache runs, and the same files read by
MDAnalysis 2.11.0 and mdtraj 1.11.2.

Host: Linux x86-64 cloud VM, 4 vCPUs (Intel Xeon 2.30 GHz), virtio disk,
Rust 1.97.0 release build of main `7fa49c22`, CPython 3.13 for the reference
readers. Each cell is the median of five runs; `results.json` has the minimum,
maximum, peak RSS, block-input counts and output checksums.

## Workload

`crates/chematic-trajectory/examples/trajectory_scale_bench.rs` writes 50,000
atoms for 400 frames. Atoms start on a 3 Å lattice and take a deterministic
random-walk step (0.05 Å standard deviation per axis) every frame inside a
periodic box, so XTC compression sees changing coordinates. File sizes: XTC
105,036,800 bytes (about 5.25 bytes per atom), TRR 240,048,000 bytes (single
precision, positions and box), DCD 240,009,796 bytes. The files are written by
chematic and are not committed; their SHA-256 values are in `results.json`.
MDAnalysis and mdtraj read all three files with the same frame count, and
their position checksums match chematic's within unit and float32 rounding.

"Cold" runs evict the file from the page cache with `posix_fadvise(DONTNEED)`
after `fsync`. Every cold run reported the whole file as block input
(`ru_inblock`); warm runs reported none.

## Sequential read of all frames (seconds)

| Format | Cache | chematic | MDAnalysis | mdtraj |
| --- | --- | ---: | ---: | ---: |
| XTC | cold | 1.145 | 1.262 | 0.883 |
| XTC | warm | 1.130 | 1.252 | 1.052 |
| TRR | cold | 0.378 | 1.845 | 1.347 |
| TRR | warm | 0.364 | 1.629 | 1.456 |
| DCD | cold | 0.135 | 0.876 | 0.370 |
| DCD | warm | 0.097 | 0.717 | 0.289 |

Times are whole-process wall times, so the Python readers include interpreter
and import start-up (a few hundred milliseconds); chematic's include none.
Peak RSS was 15-32 MB for chematic, 69 MB for mdtraj and 110 MB for MDAnalysis.

## Index build plus 200 random frame reads (seconds)

| Format | Cache | chematic total | chematic index | chematic reads | MDAnalysis total |
| --- | --- | ---: | ---: | ---: | ---: |
| XTC | cold | 2.148 | 1.451 | 0.682 | 0.918 |
| XTC | warm | 1.851 | 1.209 | 0.634 | 0.976 |
| TRR | cold | 0.612 | 0.417 | 0.206 | 1.136 |
| TRR | warm | 0.613 | 0.394 | 0.202 | 1.200 |
| DCD | cold | 0.200 | 0.131 | 0.065 | 0.655 |
| DCD | warm | 0.179 | 0.108 | 0.071 | 0.701 |

MDAnalysis builds its offsets lazily, so its index time is part of its total.

## Findings

- TRR and DCD reads are faster than both reference readers, cold or warm.
  Cold DCD reaches about 1.8 GB/s and TRR about 0.63 GB/s on this disk.
- XTC sequential decoding is on par with the reference readers (about 93 MB/s,
  350 frames/s at 50,000 atoms). Cold and warm times differ by less than 2 %,
  so XTC reading is bound by decompression, not storage.
- With the full-validation `XtcIndex::build`, XTC random access was about
  twice as slow as MDAnalysis because the index decodes every frame, while
  MDAnalysis only follows frame byte counts. Per-frame random reads are
  comparable (about 3.2 ms per frame). The header-only index below closes
  this gap.
- Peak memory stays flat across the 400 frames for chematic (one frame
  retained).

## Header-only XTC index

`XtcIndex::scan` records frame offsets from headers and compressed lengths,
seeking over the packed coordinates. It still checks every header field, the
atom count, compressed-stream parameters, payload length, zero padding,
truncation and the byte budget; packed coordinates are decoded and validated
when a frame is read. `XtcIndex::build` keeps the full up-front validation.
Same file and host, five runs each, `seek` mode of the example
(`XTC_FULL_INDEX=1` selects `build`):

| Index | Cache | Total | Index | 200 random reads |
| --- | --- | ---: | ---: | ---: |
| `scan` | cold | 0.706 | 0.045 | 0.628 |
| `scan` | warm | 0.594 | 0.031 | 0.554 |
| `build` | cold | 1.797 | 1.180 | 0.563 |
| `build` | warm | 1.898 | 1.245 | 0.690 |

Both indexes returned the same frames (identical checksum). MDAnalysis took
0.918 s cold and 0.976 s warm for the same task, including interpreter
start-up. The `results.json` seek rows were measured with `build`.

## Limits

One host, one synthetic coordinate model and one atom count; real
simulations, other storage (network file systems, HDD), multi-gigabyte files
and other platforms may differ. The files come from chematic's writers;
external-format compatibility is covered by the MDAnalysis fixture checks in
the format PRs. Wall times of a few tenths of a second are sensitive to
scheduling.

## Reproduce

Needs about 600 MB of disk and a Python with MDAnalysis and mdtraj.

```sh
cargo build --release -p chematic-trajectory --example trajectory_scale_bench
bin=target/release/examples/trajectory_scale_bench
dir=$(mktemp -d)
for f in xtc trr dcd; do "$bin" write "$f" "$dir/big.$f" 400 50000; done
python3 scripts/benchmarks/bench_trajectory_scale.py "$bin" "$(command -v python3)" \
  /tmp/trajectory-scale.json "$dir"
```
