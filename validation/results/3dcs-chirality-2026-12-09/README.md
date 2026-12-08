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
Representations*, ICLR 2026, https://openreview.net/forum?id=JAb0y8lkqL; and
Gaulton et al., *ChEMBL: a large-scale bioactivity database for drug
discovery*, Nucleic Acids Research 40(D1), D1100–D1107 (2012).
The coordinates were derived from xTB-optimized conformers with added noise;
they are not experimental reference poses.

`selection.json.gz` has deterministic gzip metadata (`mtime=0`) and contains
the complete selection and exclusion audit. A full second selection and
exposure screen reproduced the decompressed JSON byte-for-byte. To reproduce its decompressed
content using RDKit 2025.09.3 and the pinned files:

```sh
python3 scripts/validation/select_3dcs_chirality.py \
  --parquet /path/to/train-00000-of-00001.parquet \
  --book-dir /path/to/rdkit/Docs/Book/data --output /tmp/3dcs-selection.json
gzip -dc validation/results/3dcs-chirality-2026-12-09/selection.json.gz | cmp - /tmp/3dcs-selection.json
```

## Fixed-candidate evaluation

The selection (`1be4f0fc`) and evaluation script were committed before
candidate execution. Both arms used five conformers, seed 42, one thread,
MMFF94 and at most 1,000 iterations per conformer, as described in the
protocol. The candidate and RDKit wheel installations were checked against
50 and 969 wheel files respectively; the parent scorer loaded the pinned RDKit
wheel installation. Candidate indexed atom/bond graphs were checked against
the scorer's graph before coordinates were used.

| Measure | chematic 1.3.3 | RDKit 2025.09.3 |
| --- | ---: | ---: |
| Molecules with successful evaluation | 100 / 100 | 100 / 100 |
| Generated optimized conformers | 500 / 500 | 500 / 500 |
| Own optimizer reported convergence | 500 / 500 | 500 / 500 |
| Conformers with specified stereo inversion | 0 / 500 | 0 / 500 |
| Conformers with specified stereo unassigned | 0 / 500 | 0 / 500 |
| Conformers with any flagged bond / angle / clash | 0 / 500 | 0 / 500 |

Across the 100 scoring graphs, 452 specified atom labels and 17 specified bond
labels were checked; 13 molecules included bond labels. All molecules had
complete UFF reference parameters for the bond and angle screen. The geometric
thresholds are intentionally loose: 50% relative deviation for bond lengths,
35° for angles (with 60°/90° small-ring references), and 0.65 times the sum of
van der Waals radii for nonbonded heavy-atom pairs more than two bonds apart.
All 100 molecules were successfully evaluated in both arms; all 1,000
conformers used MMFF94. There were no timeouts, embedding failures, short
ensembles or UFF fallbacks in this run.

The median common-MMFF Cartesian gradient L2 norm was 0.00610 kcal mol⁻¹ Å⁻¹
for chematic and 0.00537 for RDKit; maxima were 0.08356 and 0.04291
respectively. For the paired per-molecule minimum energies, chematic minus
RDKit had median approximately −3.93e-8 kcal/mol and range −13.24 to +12.19.
The optimizers use different version-specific stopping rules, and their five
conformers are not paired as identical structures, so these figures are
observations, not a general energy or performance ranking.

The source molecules were selected from a ChEMBL-derived set after screening
specified tracked files; remaining blind spots are listed above. Their source
geometries contain artificial perturbations. The stereo and geometry checks
use RDKit as the common scorer, and cannot rule out errors shared with that
scorer, subtle geometric defects, untested stereo types, or broader historical
exposure. Passing this evaluation does not establish experimental pose accuracy
or general performance across chemical space. `evaluation.json.gz` records
all rows, atom and bond stereo results, check coverage, optimizer status,
common MMFF energies and gradients, and source/script/wheel hashes. A full
second evaluation reproduced the decompressed JSON byte-for-byte. The
compressed data reports are distributed under CC BY-SA 4.0 with the 3DCS and
ChEMBL attribution above.

```sh
PYTHONPATH=/path/to/rdkit2025/site python3 -s scripts/benchmarks/evaluate_3dcs_chirality.py \
  --selection validation/results/3dcs-chirality-2026-12-09/selection.json.gz \
  --chematic-wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl \
  --chematic-site /path/to/chematic/site --rdkit-wheel /path/to/rdkit-2025.9.3-cp313-cp313-macosx_11_0_arm64.whl \
  --rdkit-site /path/to/rdkit2025/site --output /tmp/3dcs-evaluation.json
```
