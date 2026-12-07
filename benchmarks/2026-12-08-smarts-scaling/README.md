# One million SMARTS batches: thread scaling

Published chematic 1.3.1 processed one million SMILES against 100 mixed
SMARTS using `SmartsSet.get_matches_smiles` in batches of 10,000. Five
fresh-process blocks rotated the order of 1, 2, 4, 8, 16 and 32 requested
threads on one Apple M4 host. All runs processed every row without parse
errors and produced the same match-mask SHA-256. That hash also matches the
RDKit 2026.9.3 mask for this input and query set from the [million-row
comparison at commit 4337baf](https://github.com/kent-tokyo/chematic/blob/4337baf542032861227776375cf8f7034041716d/benchmarks/2026-12-08-million-smarts/README.md).
This is hash-based evidence; the comparison excludes atom counts.

| Requested threads | Median seconds | Range, five blocks | Median paired speedup vs 1 | Median peak RSS |
|---:|---:|---:|---:|---:|
| 1 | 18.153 | 18.123–18.177 | 1.000× | 57,180,160 bytes |
| 2 | 10.500 | 10.423–10.508 | 1.731× | 57,081,856 bytes |
| 4 | 6.054 | 5.740–6.098 | 2.995× | 58,179,584 bytes |
| 8 | 4.453 | 4.293–4.457 | 4.080× | 59,473,920 bytes |
| 16 | 3.814 | 3.724–3.850 | 4.766× | 60,997,632 bytes |
| 32 | 3.865 | 3.816–3.875 | 4.696× | 62,439,424 bytes |

Ratios are medians of per-block one-thread/thread-count ratios. This single
host reports 10 logical CPUs; 16 and 32 threads oversubscribe that machine.
Five blocks on a shared host do not establish scaling elsewhere. RSS is the
whole-process high-water mark including Python and imports. Each run reported
zero error rows, and the output hashes agree across all 30 runs.

## Timed boundary

Each timed batch call includes Python argument conversion, parsing, pattern
matching and return of the lists of matched pattern indices. It also includes
construction of the requested Rayon pool for each call in the published
1.3.1 package. File reads, SMARTS compilation, and conversion of indices into
comparison masks and hashes are outside the timed intervals. The reported
seconds sum those intervals; they are not file-to-file wall times. The dataset
and mixed query set are the same as the linked comparison, including the `*`
query and 7,461,238 matching pairs.

[Raw observations](smarts-scaling-results.json) and the actual local
[worker](smarts-scaling-worker.py) and [driver](run-smarts-scaling.py) are
retained. Their paths are specific to this machine. The parameterized
[runner](../../scripts/benchmarks/bench_smarts_scaling.py) implements the same
measured calls and was smoke-tested for two blocks on 1,000 rows; it was not
the driver used for the full measurement. Its masks also matched the first
1,000 RDKit outputs. Query compilation and file I/O remain outside the timer.

The input SHA-256 is
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`;
the newline-joined patterns hash is
`833bb607b825de50a7ebc3cd912f5fec6b95291e68092a4d91bfd30f8e05894e`.
The match-mask output SHA-256 is
`744f3d9c789bdc5583c18e6604b2fb4c4c75ba6862f5405bca2226facb3547f4`.
The chematic wheel SHA-256 is
`8b92d92ae313c49184307b15f5c9d6827c5ffef15e180ffb61a7f521452cb6bf`.

## Reproduce

Recreate the pinned input and mixed query JSON using the extraction steps in
the linked comparison, install the published wheel in an isolated directory,
and run:

```sh
python3 scripts/benchmarks/bench_smarts_scaling.py --corpus chembl36-million.smi --patterns mixed.json --site /path/to/chematic --output scaling.json --batch 10000 --limit 1000000 --blocks 5
```

The requested thread counts can create many threads and the batch outputs can
use substantial memory. Choose limits appropriate for the host when exploring.
