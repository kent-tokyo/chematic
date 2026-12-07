# One million molecules against 100 PAINS SMARTS

Three rotating fresh-process blocks compared chematic 1.3.1, RDKit 2026.9.3,
and COSMolKit 0.6.5 on one Apple M4 host. Each arm parsed one million identical
SMILES and checked the same 100 precompiled SMARTS for every molecule. Every
arm completed every row. Atom counts and every one of the 100 million Boolean
match results agreed across all three arms.

| Package | Median seconds | Range, three blocks | Median peak RSS |
|---|---:|---:|---:|
| chematic 1.3.1 | 13.993 | 13.867–14.012 | 50,987,008 bytes |
| RDKit 2026.9.3 | 405.300 | 405.083–407.031 | 46,317,568 bytes |
| COSMolKit 0.6.5 | 421.222 | 419.044–421.252 | 57,737,216 bytes |

Median paired time ratios were 28.965× versus RDKit and 30.061× versus
COSMolKit. These observations describe this one input, query set, host and
software combination. They do not establish a general search ranking. Three
blocks on a shared host provide limited evidence about timing variability.

The first 100 nonempty SMARTS from RDKit's WEHI PAINS file produce only 1,226
matching molecule–pattern pairs among 100 million checks, across 1,226
molecules. This is a sparse screening workload where exact prefilters can
exclude most patterns. Different match rates or query complexity can change
the outcome.

## Timed boundary and validation

The timed section decodes each SMILES, parses the molecule, obtains its atom
count, and returns the matching pattern indices. Pattern compilation, file I/O,
conversion of indices to a comparison mask, and process startup are excluded.
Times are accumulated per-row intervals, not total file-to-file wall time.
`chematic.SmartsSet.get_matches` evaluates the set in one call; RDKit and
COSMolKit use one precompiled query call per pattern. All are single-process,
single-thread paths.

The [initial block](smarts-first-block.json) and the [two additional blocks](paired.json)
used the rotations chematic/RDKit/COSMolKit, RDKit/COSMolKit/chematic, and
COSMolKit/chematic/RDKit. Each arm succeeded on all rows in all blocks and
produced the same full-output SHA-256
`243d2d5e55ef944d8605142c2dc0d2363f3087c70293d34b3c604bcb3fff70fc`.
The last outputs were compared row by row, including the atom count and all
100 bits, yielding zero differences and zero errors for both
[RDKit vs chematic](rdkit-vs-chematic.json) and
[RDKit vs COSMolKit](rdkit-vs-cosmolkit.json). Earlier outputs have matching
hashes rather than retained TSVs. The TSV files are regenerated locally.

## Mixed general and PAINS queries

The 100-pattern mixed set has 29 general queries from
`bench_published_search_lane.py` followed by the first 71 PAINS queries. A
preliminary single run on the first 10,000 molecules found 71,351 matching
pairs and matching output hashes for all three products. Its per-arm metadata
is [chematic](mixed-chematic-10k.tsv.json), [RDKit](mixed-rdkit-10k.tsv.json),
and [COSMolKit](mixed-cosmolkit-10k.tsv.json).

The same mixed set was then run on one million molecules in three rotating
fresh-process blocks with the same timed boundary described above.

| Package | Median seconds | Range, three blocks | Median peak RSS |
|---|---:|---:|---:|
| chematic 1.3.1 | 18.583 | 18.520–18.624 | 50,757,632 bytes |
| RDKit 2026.9.3 | 389.375 | 388.809–390.631 | 46,006,272 bytes |
| COSMolKit 0.6.5 | 399.266 | 398.611–400.068 | 55,394,304 bytes |

Median paired ratios were 20.923× versus RDKit and 21.529× versus COSMolKit.
All three arms returned the same 100-bit masks and atom counts for all one
million rows with zero errors: [RDKit vs chematic](mixed-rdkit-vs-chematic.json)
and [RDKit vs COSMolKit](mixed-rdkit-vs-cosmolkit.json). There were 7,461,238
matching molecule–pattern pairs. All one million molecules had a match because
`*` is among the patterns. This fixed workload should not be generalized to
other patterns or a different search API.

[Raw blocks](mixed-paired.json) include matching input and pattern hashes,
per-arm times and process peak RSS. The newline-joined mixed-pattern SHA-256
is `833bb607b825de50a7ebc3cd912f5fec6b95291e68092a4d91bfd30f8e05894e`.
During the second COSMolKit run, an inactive local Rust build directory was
deleted to recover disk space. The shared-host measurement may have been
affected; the per-block timings are retained rather than discarded.

## Input and reproduction

The SMILES are the first million rows from the pinned third-party ChEMBL 36
Parquet mirror described in the [TPSA record at immutable commit 56167ce](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md).
Its extracted input SHA-256 is
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.
The mirror is a third-party conversion, not a row-by-row verification of the
original ChEMBL release. The RDKit 2026.9.3 `Data/Pains/wehi_pains.csv` SHA-256
is `806e4328cdc7ccae7453b043b9254fda4615a996ac221092a56ae7369cb54f7c`;
the newline-joined first 100 SMARTS SHA-256 is
`77334a8a882773a9948e62775c7efcb112220e4d7de394aedabfa04223e6f98e`.

The host was macOS 27.0.1 arm64, CPython 3.13.6. Wheel SHA-256 values were
`8b92d92ae313c49184307b15f5c9d6827c5ffef15e180ffb61a7f521452cb6bf`
(chematic), `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`
(RDKit), and `cc0490dcf9868a112b6978aa773592e5f77ecaeaf2599f66ac835a86c26eb235`
(COSMolKit).

```sh
python3 scripts/benchmarks/extract_pains_100.py /path/to/rdkit/Data/Pains/wehi_pains.csv pains.json
python3 scripts/benchmarks/run_million_smarts_paired.py --corpus chembl36-million.smi --patterns pains.json --output-dir smarts-output --chematic-path /path/to/chematic --rdkit-path /path/to/rdkit --cosmolkit-path /path/to/cosmolkit --blocks 3
python3 scripts/benchmarks/compare_million_smarts.py smarts-output/rdkit.tsv smarts-output/chematic.tsv
python3 scripts/benchmarks/compare_million_smarts.py smarts-output/rdkit.tsv smarts-output/cosmolkit.tsv
```

The initial block was run directly using `bench_million_smarts.py`; the runner
was then invoked with `--blocks 2 --start-order 1` to rotate the remaining
orders. The runner was also smoke-tested on 1,000 rows. Use `--mixed` on the
extractor to recreate the mixed query set, and pass the resulting JSON to the
same runner and comparator. The mixed full run used `--blocks 3` with the
default rotation.
