# One million ChEMBL 36 SMILES: Morgan fingerprint

Five rotating fresh-process blocks compared published Python wheels on an Apple
M4. Each block processed the same 1,000,000 SMILES and computed a radius-2,
2,048-bit Morgan fingerprint without chirality. Every arm successfully
processed every row. For each row, atom counts and SHA-256 hashes of the
normalized 256 fingerprint bytes agree among all three products. This is
strong hash-based evidence of fingerprint agreement, not a byte-for-byte
archive of every fingerprint or evidence for other chemistry operations.

| Package | Median seconds | Range, five blocks | Median peak RSS |
|---|---:|---:|---:|
| chematic 1.3.1 | 9.017 | 8.896–9.049 | 50,970,624 bytes |
| RDKit 2026.9.3 | 77.699 | 77.572–78.411 | 56,328,192 bytes |
| COSMolKit 0.6.5 | 63.374 | 63.033–64.080 | 54,345,728 bytes |

Median paired time ratios were 8.627× versus RDKit and 7.057× versus
COSMolKit. This describes one workload on one shared host, not a general
ranking. Five blocks are a small sample. RSS includes imports and the Python
interpreter; input molecules are streamed, not retained.

## Timed boundary and outcomes

For each row, the timed section decodes SMILES, parses it, gets the atom count,
and produces the native fingerprint result. Timings sum the per-row intervals.
File reads and writes, process startup, imports, conversion to a common byte
order and SHA-256 calculation are outside that boundary. RDKit and COSMolKit
use fingerprint generators initialized before timing. Normalization packs bit
`i` into bit `i % 8` of byte `i // 8`; chematic already returns those bytes.

[The five raw blocks](paired.json) contain each process result, input hash,
output hash and peak RSS. Each arm used the same input SHA-256
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.
All output TSVs had one million rows, and each arm's whole-output hash was
`cace2af36f68a6039bf5ab9d4fc5c72a553f57f2485ab7fe7728e7fd9a51313f` in
all five blocks. The separate row comparators report
[RDKit vs chematic](rdkit-vs-chematic.json) and
[RDKit vs COSMolKit](rdkit-vs-cosmolkit.json). A matching SHA-256 is not
mathematical proof that the underlying bit vectors are identical.

An earlier single run against locally installed RDKit 2025.09.3 yielded one
fingerprint difference at one-based row 324328. Its [run metadata](morgan-million-rdkit-2025.json)
is retained. For that molecule, the older RDKit assigned a different aromatic
subgraph; RDKit 2026.9.3 and chematic produced the same fingerprint. The old
per-row output was replaced by the current RDKit run, so this specific count
is not independently auditable from the committed artifacts alone.

## Input and reproduction

The input is the first million rows of the first two molecules Parquet shards
from the [lukaskim/ChEMBL-36 mirror](https://huggingface.co/datasets/lukaskim/ChEMBL-36)
at revision `f855931b54232a39f20fdc1ab892194d0827b463`. It is a third-party
conversion of [ChEMBL 36](https://doi.org/10.6019/CHEMBL.database.36). The
[preceding TPSA record and extraction tool](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md)
pin the shard checksums and extraction procedure. The million-row input is not
checked in.

The host was macOS 27.0.1 arm64, CPython 3.13.6. Wheel SHA-256 values:

- chematic 1.3.1: `8b92d92ae313c49184307b15f5c9d6827c5ffef15e180ffb61a7f521452cb6bf`
- RDKit 2026.9.3: `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`
- COSMolKit 0.6.5: `cc0490dcf9868a112b6978aa773592e5f77ecaeaf2599f66ac835a86c26eb235`

Install wheels into separate directories, extract the pinned corpus, and run:

```sh
python3 scripts/benchmarks/run_million_morgan_paired.py --corpus chembl36-million.smi --output-dir morgan-output --chematic-path /path/to/chematic --rdkit-path /path/to/rdkit --cosmolkit-path /path/to/cosmolkit --blocks 5
python3 scripts/benchmarks/compare_million_morgan.py morgan-output/rdkit.tsv morgan-output/chematic.tsv
python3 scripts/benchmarks/compare_million_morgan.py morgan-output/rdkit.tsv morgan-output/cosmolkit.tsv
```

Keep enough disk space for three per-row TSVs. A preliminary COSMolKit run was
invalidated when the disk filled; the worker now fails on output-write errors,
and that incomplete run is excluded from all reported results.
