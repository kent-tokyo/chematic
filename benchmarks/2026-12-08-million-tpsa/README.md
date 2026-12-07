# One million ChEMBL 36 SMILES: parse and TPSA

On one Apple M4 host, this streaming Python workload processed one million
SMILES with chematic 1.3.1, RDKit 2025.09.3 and COSMolKit 0.6.5. Each
product produced one million results. Atom counts agreed exactly and TPSA
agreed within an absolute tolerance of 1e-9 for every row. This verifies those
outputs only; it does not establish full graph, stereochemistry, or toolkit
compatibility.

| Package | Median seconds | Range, five blocks | Median peak RSS |
|---|---:|---:|---:|
| chematic 1.3.1 | 6.020 | 5.945–6.077 | 49,627,136 bytes |
| RDKit 2025.09.3 | 57.138 | 57.054–57.562 | 58,802,176 bytes |
| COSMolKit 0.6.5 | 53.911 | 53.667–53.974 | 51,773,440 bytes |

Medians of paired elapsed-time ratios are 9.543× versus RDKit and 8.920×
versus COSMolKit. These are observations of this specific workload and host,
not a claim about other functions, versions, or hardware. Five blocks are a
small sample on a shared host. Peak RSS includes the Python interpreter and
imports, and the worker streams molecules rather than retaining the corpus.

## What was timed

Each row's timed section decodes the SMILES, parses a molecule, gets the atom
count, computes RDKit-default TPSA (excluding S/P), checks finiteness, and
formats an outcome. The reported value is the sum of these per-row intervals.
Reading lines from disk, writing result rows, process startup, imports and
cross-product comparison are excluded. This is not total file-to-file time.
All arms use a single process and the same row order. An initial full run
captured [chematic](million-chematic-1.tsv.json), [RDKit](million-rdkit-1.tsv.json),
and [COSMolKit](million-cosmol-1.tsv.json) metadata. Five fresh-process blocks
then rotated arm order, verifying each output hash against its initial run.
The full observations are in [million-pairs.json](million-pairs.json).
The exact local driver is [run_million_pairs.py](run_million_pairs.py); the
parameterized [runner](../../scripts/benchmarks/run_million_tpsa_paired.py)
uses the same worker and rotation. The latter was checked on 100 rows, but was
not the driver used for the full measurement.

[RDKit vs chematic](rdkit-vs-chematic.json) and
[RDKit vs COSMolKit](rdkit-vs-cosmolkit.json) show one million agreements,
zero mismatches and zero errors. The chematic and COSMolKit serialized results
are byte-identical. The maximum absolute RDKit vs chematic TPSA difference was
1.7763568394002505e-15. Per-row TSV files are not checked in; their hashes are
in the records, and the worker and comparator below regenerate and compare them.

## Input and software

The input is the first 1,000,000 rows from the first two molecules Parquet
shards of the [lukaskim/ChEMBL-36 mirror](https://huggingface.co/datasets/lukaskim/ChEMBL-36)
at revision `f855931b54232a39f20fdc1ab892194d0827b463`. The mirror states it
was derived from the [ChEMBL 36 release](https://doi.org/10.6019/CHEMBL.database.36);
this is a third-party conversion, not a direct verification of every row
against EMBL-EBI's original. The two shard SHA-256 values are
`8f67f8bf77ede98e90c7da06b7764e99cffc9c8a35a75af24d074c7f15d9e281` and
`4c6c478c00f37bedec3433c5fc1ad3b89f71cc6118004f7cdeff5af98b09d09e`.
The extracted SMILES file SHA-256 is
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.
The extractor checks both shard hashes, requires all rows, and preserves order.

The host was Apple M4, macOS 27.0.1 arm64, CPython 3.13.6. Published wheel
hashes were `8b92d92ae313c49184307b15f5c9d6827c5ffef15e180ffb61a7f521452cb6bf`
(chematic) and `cc0490dcf9868a112b6978aa773592e5f77ecaeaf2599f66ac835a86c26eb235`
(COSMolKit). RDKit was a locally installed package, not a retained wheel;
its `rdkit/Chem/rdchem.so` hash was
`588e36f27b2d2683988378b43b24e2cdfb581d571744bb2257f6188750403cea`.
That extension hash does not identify every dependency of the RDKit install.

## Reproduction

Download the first two shards at the pinned mirror revision. Then, with
`pyarrow` installed and the compared wheels installed into separate directories:

```sh
python3 scripts/benchmarks/extract_chembl36_million.py part0.parquet part1.parquet chembl36-million.smi
python3 scripts/benchmarks/run_million_tpsa_paired.py --corpus chembl36-million.smi --output-dir million-output --chematic-path /path/to/chematic --cosmolkit-path /path/to/cosmolkit --rdkit-path /path/to/rdkit --blocks 5
python3 scripts/benchmarks/compare_million_tpsa.py million-output/rdkit.tsv million-output/chematic.tsv
python3 scripts/benchmarks/compare_million_tpsa.py million-output/rdkit.tsv million-output/cosmolkit.tsv
```

The corpus and per-row outputs are generated locally and are not committed.
