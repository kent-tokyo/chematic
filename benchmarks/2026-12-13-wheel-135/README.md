# Published chematic 1.3.5 and RDKit 2026.9.3 on ChEMBL 36

On 13 December 2026 we ran the two published Python wheels on the same
million SMILES and checked every row. Both processed all 1,000,000 inputs
in each workload with no failures, refusals or skipped rows.

| One million ChEMBL 36 SMILES, including parsing | chematic 1.3.5 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 14.046 s | 402.170 s | 28.6× |
| Morgan fingerprint (radius 2, 2,048 bits) | 7.692 s | 78.091 s | 10.2× |
| TPSA | 4.860 s | 62.877 s | 12.9× |

## What was timed

The [full run](million.json) records **one exploratory observation per cell**.
The driver ran SMARTS, Morgan, then TPSA, starting a fresh process for each
package, chematic first. Each time sums per-row intervals. There was no
separate warm-up, CPU pinning or per-row timeout. The host was shared.
These ratios describe that run only. One pass cannot estimate run-to-run
uncertainty or establish a release-wide ranking.

Each interval includes decoding the SMILES, parsing it, reading the atom
count and calling the operation. Startup, file I/O and output comparison
are excluded. Atom counts matched on every row.

- **SMARTS.** Both engines precompiled the same 29 general patterns and
  71 PAINS patterns, including a wildcard in the general set. Each molecule
  required one Python call to `SmartsSet.get_matches` or 100 calls to
  `HasSubstructMatch`. Building the list of matching indices is timed.
  Packing it into a bit mask is excluded. All 100 million decisions agreed,
  with 7,461,238 matching pairs.
- **Morgan.** `rdkit_ecfp_config(2, 2048)` and `GetMorganGenerator(radius=2,
  fpSize=2048).GetFingerprint` returned fingerprints with identical SHA-256
  hashes per row after normalization to 256 bytes. Normalization and hashing
  are excluded.
- **TPSA.** `rdkit_tpsa` and `CalcTPSA` agreed within an absolute tolerance of
  1e-9 on every row. The timed code checks finiteness and formats the result
  to 17 significant digits.

## Repeated sample

To measure variability separately, [repeat.py](repeat.py) selects zero-based
rows 0, 1000, …, 999000. It runs 21 process pairs per workload on these same
1,000 rows, alternating which package goes first. The workers use the same
options and timing boundaries as above. Every output hash was stable across
repeats for its engine. The last pair passed each row-wise comparison.

| Sample workload | Median paired RDKit / chematic time | 95% bootstrap interval | Minimum ratio |
|---|---:|---:|---:|
| 100 SMARTS | 52.63 | 52.14–52.97 | 33.83 |
| Morgan | 53.94 | 53.64–54.06 | 45.41 |
| TPSA | 79.67 | 79.44–80.33 | 59.21 |

**First-call cost matters on this short sample.** The timer includes the
first parse in each process. In a separate diagnostic using the same RDKit
wheel and sample, the first `Chem.MolFromSmiles` call took 0.454 s out of
0.520 s for the first pass. A second pass in that process took 0.065 s.
This diagnostic timed parsing alone. It illustrates why these ratios are
unsuitable for estimating steady-state throughput.

The [paired observations](repeat.json) include order and nanoseconds.
Intervals use the 250th and 9,750th sorted medians of 10,000 resamples of
the 21 paired ratios with replacement (seed 20261213 per workload). They
describe timing variation on this fixed sample only. No million-row time
was extrapolated from it.

## Inputs and environment

- Apple M4, macOS 27.2.1 arm64, CPython 3.13.6, NumPy 2.5.5, Pillow 13.0.0.
  One thread per worker. No local recompilation or compiler overrides.
- `chematic-1.3.5-cp313-cp313-macosx_11_0_arm64.whl` SHA-256
  `9d10644cfd444408c8976c2c7c47cb6807d0f970e33ffdbf8b040e01bf65a35a`.
- `rdkit-2026.9.3-1-cp313-cp313-macosx_11_0_arm64.whl` SHA-256
  `c80ba6e6d29796d4eeede9a704698ae7203ab14db2482bdad58feeb783c86570`.
  Installed files matched the contents of both wheels, excluding the
  installer-maintained RECORD files.
- The first million canonical SMILES, in order, from the first two
  [ChEMBL 36 mirror shards](https://huggingface.co/datasets/lukaskim/ChEMBL-36/tree/f855931b54232a39f20fdc1ab892194d0827b463/molecules).
  The [extractor](../../scripts/benchmarks/extract_chembl36_million.py)
  checks both shard hashes. The output SHA-256 was
  `9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.
- The newline-joined pattern SHA-256 was
  `833bb607b825de50a7ebc3cd912f5fec6b95291e68092a4d91bfd30f8e05894e`.
  Both inputs match the [earlier mixed SMARTS run](../2026-12-08-million-smarts/README.md).
  The previous TPSA comparison used RDKit 2025.09.3. This run uses 2026.9.3
  for all three operations.

## Reproduction

Run from the repository root in a fresh CPython 3.13 environment. Use the
[benchmark workers at 7e9e1dad1](https://github.com/kent-tokyo/chematic/tree/7e9e1dad1393b17238b1d7c642a535ca2b1008a3/scripts/benchmarks)
and this directory’s repeat script. The JSON records retain the worker
reports and comparisons. The large TSV files are regenerated locally.

```bash
set -eu
python -m pip install --only-binary=:all: chematic==1.3.5 rdkit==2026.9.3 numpy==2.5.5 pillow==13.0.0 pyarrow==26.0.1
d=$(mktemp -d)
base=https://huggingface.co/datasets/lukaskim/ChEMBL-36/resolve/f855931b54232a39f20fdc1ab892194d0827b463/molecules
for i in 0 1; do
  curl -fsSL "$base/train-0000$i-of-00003.parquet" -o "$d/$i.parquet"
done
s=scripts/benchmarks
python "$s/extract_chembl36_million.py" "$d/0.parquet" "$d/1.parquet" "$d/million.smi"
pains=$(python -c 'from rdkit import RDConfig; print(RDConfig.RDDataDir + "/Pains/wehi_pains.csv")')
python "$s/extract_pains_100.py" "$pains" "$d/mixed.json" --mixed
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python "$s/run_million_three_ops.py" --corpus "$d/million.smi" --patterns "$d/mixed.json" \
  --output-dir "$d/results" --arm "published=$(command -v python)" \
  --rdkit-python "$(command -v python)" --blocks 1 --rdkit-blocks 1
for op in smarts morgan tpsa; do
  python "$s/compare_million_$op.py" "$d/results/$op-rdkit.tsv" \
    "$d/results/$op-published.tsv" > "$d/results/$op-agreement.json"
done
python benchmarks/2026-12-13-wheel-135/repeat.py "$d/million.smi" "$d/mixed.json" > "$d/repeat.json"
echo "$d"
```
