# 3DCS chirality: preregistered selection

The [protocol](../../manifests/3dcs-chirality-protocol-2026-12-09.md) was
committed as `6939de7c7e50e1e6added18f259420a50e96e683` before the pinned
parquet data were downloaded. Selection and evaluation scripts were committed
as `1b7d6658` before the selection result was observed; gzip support was then
added to the evaluation script solely to store the large selection report
compactly, before running either candidate or comparator.

From the 14,903 source stereoisomer rows, 13,104 met the fixed source-only
eligibility checks. The fixed-tree and RDKit Book screen processed 367 unique
files/blobs covering 790 tree/path references, with 516,596 parsed or attempted
structure values, of which 1,743 were unparseable; no file-level parse errors
were reported. It excluded 1,098 source rows with known matching non-isomeric
connectivity. After deterministic hash ordering and the distinct-parent and
distinct-connectivity rules, exactly 100 rows were selected. The report records
all 14,803 nonselected rows with reasons, source paths and blob hashes.

The selected 100 have distinct source parent IDs and non-isomeric keys. This
is a bounded screen over the specified file types and named fields in two
fixed tracked trees plus two RDKit Book files. Unparseable values, unnamed
fields, other file formats, untracked files, private history and external
development data are outside its proof. Therefore this is a screened
prospective set, not proof of universal historical non-exposure. The 854
source-label mismatches are selection exclusions, not conclusions about errors
in the upstream dataset.

The source is [3DCS chirality](https://huggingface.co/datasets/EscheWang/3dcs-chirality)
revision `b877dd661469358e8fe0aa40f09ef87a75dec929`, SHA-256
`bc805c523bbb96ed018c8dc859d190caf2730b5137dbe8f40bbce35aee7e44ee`.
The 3DCS authors release the data under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
and identify ChEMBL as the chirality source. Cite Wang et al., *3DCS: Datasets
and Benchmark for Evaluating Conformational Sensitivity in Molecular
Representations*, ICLR 2026, and the source authors' requested ChEMBL citation.
The coordinates were derived from xTB-optimized conformers with added noise;
they are not experimental reference poses.

`selection.json.gz` has deterministic gzip metadata (`mtime=0`) and contains
the complete selection and exclusion audit. To reproduce its decompressed
content using RDKit 2025.09.3 and the pinned files:

```sh
python3 scripts/validation/select_3dcs_chirality.py \
  --parquet /path/to/train-00000-of-00001.parquet \
  --book-dir /path/to/rdkit/Docs/Book/data --output /tmp/3dcs-selection.json
gzip -dc validation/results/3dcs-chirality-2026-12-09/selection.json.gz | cmp - /tmp/3dcs-selection.json
```
