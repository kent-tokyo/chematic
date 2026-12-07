# Population-sorted prepared fingerprint search

On one Apple M4, grouping fingerprints by set-bit count improves selective
Tanimoto threshold searches while preserving results. This is an opt-in,
immutable index layout; the default remains unchanged. Sorting happens once
at construction, permutes fingerprints in place, and uses temporary memory
for the permutation and original input positions. Actual costs depend on the
input, machine, cutoff and number of searches.

## Ten million filtered PubChem records

The table reports median query time over 10 queries in three rotating,
fresh-process blocks. Both chematic modes use the same wheel, differing only in
`population_sorted`. FPSim2 0.7.5 uses RDKit 2026.09.3 and a prebuilt HDF5
index. All use single-threaded searches and RDKit-compatible 2048-bit Morgan
fingerprints. Results include Python call and result creation costs; the first
query in each process is included. `k` was large enough to return all hits.
Speedup is the median of paired original/sorted query ratios, rather than a
ratio of the displayed medians.

| Tanimoto cutoff | Original ms | Sorted ms | FPSim2 ms | Paired speedup |
| --- | ---: | ---: | ---: | ---: |
| 0.70 | 59.160 | 47.113 | 42.341 | 1.28× |
| 0.90 | 59.184 | 17.600 | 15.687 | 3.36× |
| 0.99 | 14.084 | 1.869 | 1.737 | 7.58× |
| 1.00 | 18.902 | 1.683 | 1.735 | 11.53× |

Across 120 query/cutoff/block comparisons, sorted and original results were
identical, FPSim2 returned the same IDs, and its maximum score difference was
2.87e-8 (tolerance 1e-6). Top-10 results also matched between chematic modes.
At 0.99 all returned fingerprints in this sample were exact matches; this
measurement does not establish speed on non-identical near matches. A separate
Rust test covers non-identical fingerprints at and around cutoff boundaries.
FPSim2 was faster at cutoffs 0.70, 0.90 and 0.99 on this sample; the 1.00
measurements are close and do not establish a general winner.

The input comprises 10 million distinct PubChem CID records, not necessarily
10 million distinct molecular structures. It was filtered to retain only rows
where the original chematic source and RDKit agreed on atom counts and
fingerprints: 949 of the first 10,000,949 records were excluded. The 10 query
molecules were selected from this filtered set for 20–35 heavy atoms and 40–80
set bits. These choices bias the sample. The uncompressed SMILES SHA-256 is
`ec570e69d33b3a74b628ecaddb7430c996c8eedefcdd7c3a57529c35b42d91a1`;
the HDF5 index SHA-256 is
`5508daf921dcb36aebba618074aef5a97efe2d3b6009716acdabddd5369731f3`.
Full input provenance, selection, index validation and the builder metadata
exception are documented in the [input benchmark record](https://github.com/kent-tokyo/chematic/blob/70b32e2760f7c997ef826ffb2dab0daf02c8bc19/benchmarks/2026-12-08-pubchem-ten-million/README.md).

Median chematic construction was 138.64 s original and 139.10 s sorted,
excluding loading SMILES; FPSim2 loaded its already-built HDF5 in 3.48 s.
These are different operations, and index creation time for FPSim2 was not
recorded. Process high-water RSS varied from 4.28–4.68 GiB for sorted and
4.55–4.65 GiB for original, including input and transient allocations; these
are not isolated measurements of index size. The wheel used for both modes
has SHA-256 `92ad73c3c0178a54a5bb41a47f98450298fb4ddc37f276c4bc0bd44a13a78ad5`;
only comments and tests changed after it was built.

## One million ChEMBL records

Six alternating fresh-process blocks, 10 fixed queries, identical ordered
result hashes. Median timings per query below; paired speedups are medians of
paired ratios. ChEMBL SMILES SHA-256:
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.

| Search | Original ms | Sorted ms | Paired speedup |
| --- | ---: | ---: | ---: |
| top 10, no cutoff | 5.990 | 6.008 | 1.00× |
| cutoff 0.70, top 10 | 5.896 | 4.642 | 1.27× |
| cutoff 0.90, top 10 | 5.905 | 1.863 | 3.21× |
| cutoff 0.99, top 10 | 1.289 | 0.185 | 7.06× |
| cutoff 1.00, top 10 | 1.779 | 0.186 | 9.84× |

Median index construction was 8.888 s original versus 8.948 s sorted; median
whole-process peak RSS was 537,280,512 versus 553,091,072 bytes. Here too,
0.99 returned only exact fingerprint matches for the chosen queries. The
raw observations and as-run scripts in this directory use local `/private/tmp`
paths and require the datasets and environments described above; they are
retained to make the measurement procedure inspectable.
