# Published Python package comparison, v1.2.6, 2026-11-28

This record measures the published chematic 1.2.6 wheel against the two
previous releases and two competitors. All five wheels came from PyPI and ran
on the same host, with the same inputs and in the same session:

| Arm | Wheel | SHA-256 |
|---|---|---|
| chematic 1.2.4 | `chematic-1.2.4-cp313-cp313-manylinux2014_x86_64…whl` | `4d398e8d1d935b5bc465ee718e6cf0835ad5ff6e3049610aeea158acbf55a548` |
| chematic 1.2.5 | `chematic-1.2.5-cp313-cp313-manylinux2014_x86_64…whl` | `8a2103052ff5db939d1b6adcd1addd46b57a7a34e2a784b8c2276b36aa32b66d` |
| chematic 1.2.6 | `chematic-1.2.6-cp313-cp313-manylinux2014_x86_64…whl` | `95a2746c143f8af87f80dd2e21d565d96cb5adce441ca1b7228d0dac73f821fd` |
| RDKit 2026.9.2 | `rdkit-2026.9.2-cp313-cp313-manylinux_2_28_x86_64.whl` | `d01598fffdcd48088661c57f97ba333d45ac5fd57ef69f649fd46eb5cb2453db` |
| COSMolKit 0.6.4 | `cosmolkit-0.6.4-cp313-cp313-manylinux_2_17_x86_64…whl` | `f9080e2a7a106e678472bd81cb2caf58d37592df7bdd049041643de069d95d30` |

**Host.** A shared Linux x86-64 cloud container (`Linux-6.18.44-fc-v880-x86_64-with-glibc2.39`, 4 vCPUs) running CPython 3.13.18. Each arm was installed into its own `--target` directory and ran in fresh processes. The load average stayed between 0.1 and 2.1. RDKit 2026.09.3 was not on PyPI when this was measured; 2026.9.2 was the latest PyPI release. These numbers are only valid for this host and must not be combined with the macOS arm64 records.

Each lane reports failures, refusals, timeouts and unevaluable rows as counts. Timings are reported as a distribution, not only the median.

## Published accuracy gates for 1.2.6

The [Release run for v1.2.6](https://github.com/kent-tokyo/chematic/actions/runs/46156664987) installed the published PyPI wheels on Linux x86-64 (cp39), macOS arm64, macOS x86-64 and Windows (cp312). For each platform, the `Verify published chemistry` jobs compared every count with [the v1.2.6 expected manifest](../validation/published-wheel-chemistry-gates-expected-v1.2.6.json), and all eight jobs passed. The manifest values were carried forward from v1.2.5, and the 1.2.6 published wheels reproduced them on all four platforms. They are no longer only an acceptance threshold. The counts cover 83 reaction fixtures, the 310k SMARTS profile, CIP, hybridization, Morgan, MMFF94 and MOL stereo on the exposed 10k and ChEMBL 5k corpora, the descriptor stress set and the BioTransformer rule corpus. They also include the 265 A6 3D rows; on Linux, 265 of 265 were independently sound and stereo-clean with no gross clash, and the coordinates matched the reference SHA-256. The run itself does not retain artifacts in this repository.

## Descriptors and fingerprints

The script is [`bench_python_speed_frontier.py`](../scripts/benchmarks/bench_python_speed_frontier.py). It used rows 0–999 of the pinned [RDKit.js corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) (SHA-256 `f48777e9…eee95f`), 8 operations, and 20 blocks of five fresh processes in rotating order.

**Accuracy.** Every chematic release agreed with RDKit on all 1,000 rows for all 8 operations, with 0 mismatches: TPSA, Labute ASA, QED, ring count, Morgan r2/2048, chiral Morgan r2, Morgan r3/2048 and MACCS. The comparison is exact for fingerprints and within 1e-9 for floats. COSMolKit also agreed with RDKit on all rows. The three chematic releases produced identical outputs. No parse failures or nonfinite values occurred, so no rows were excluded.

**Speed.** The values below are 20-block medians in milliseconds per 1,000 molecules, with the 10th–90th percentile in parentheses.

Parse plus operation:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.4 | 8.22 (7.95–8.85) | 8.34 (8.01–10.67) | 272.6 (269.2–295.2) | 8.78 (8.50–12.69) | 14.0 (13.5–15.3) | 34.3 (33.3–35.3) | 16.8 (16.6–18.2) | 333.1 (327.8–340.0) |
| chematic 1.2.5 | 8.20 (7.82–8.65) | 8.15 (8.00–8.83) | 277.9 (273.7–302.9) | 8.83 (8.14–9.61) | 14.0 (13.2–15.0) | 34.5 (33.0–36.4) | 16.9 (16.1–19.8) | 344.4 (334.0–361.1) |
| chematic 1.2.6 | 8.07 (7.79–8.68) | 8.16 (7.97–9.14) | 275.0 (270.9–289.1) | 8.83 (8.07–9.46) | 14.1 (13.6–14.8) | 33.7 (32.7–44.8) | 17.0 (16.3–17.7) | 339.8 (331.5–374.3) |
| RDKit 2026.9.2 | 138.3 (132.8–156.5) | 104.3 (101.3–106.8) | 1138.1 (1021.3–1228.0) | 131.3 (128.1–137.0) | 168.0 (163.5–208.7) | 169.5 (165.3–183.8) | 182.1 (172.2–210.4) | 717.3 (690.4–779.0) |
| COSMolKit 0.6.4 | 100.2 (98.8–120.3) | 99.1 (96.1–111.8) | 986.9 (943.9–1094.9) | 98.2 (95.8–108.4) | 118.4 (115.1–127.2) | 118.8 (116.1–132.6) | 124.7 (122.4–131.7) | 894.2 (882.7–977.1) |

First call on freshly parsed molecules:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.4 | 2.84 (2.68–3.42) | 2.65 (2.44–3.07) | 262.6 (258.2–280.6) | 3.66 (3.49–4.36) | 7.66 (7.41–8.19) | 26.7 (26.4–27.8) | 10.7 (10.3–11.2) | 325.0 (319.8–348.5) |
| chematic 1.2.5 | 2.82 (2.62–3.11) | 2.67 (2.43–2.99) | 267.2 (258.2–278.7) | 3.61 (3.46–4.05) | 7.87 (7.44–8.19) | 27.0 (25.9–28.6) | 10.8 (10.4–12.5) | 331.2 (326.0–380.9) |
| chematic 1.2.6 | 2.77 (2.61–3.14) | 2.66 (2.46–3.05) | 267.7 (259.8–289.8) | 3.69 (3.50–4.02) | 7.73 (7.54–8.15) | 26.7 (26.0–27.9) | 10.8 (10.4–11.4) | 332.6 (326.0–347.7) |
| RDKit 2026.9.2 | 6.52 (5.99–7.91) | 5.04 (4.52–5.55) | 949.9 (855.9–1026.7) | 0.50 (0.43–0.55) | 33.6 (31.9–37.8) | 33.4 (32.3–34.6) | 41.7 (40.9–44.3) | 564.4 (555.9–606.3) |
| COSMolKit 0.6.4 | 2.62 (2.31–3.30) | 1.93 (1.66–2.33) | 858.0 (827.4–919.0) | 0.53 (0.45–0.63) | 19.3 (18.7–21.9) | 20.9 (19.9–22.0) | 24.7 (24.0–26.2) | 772.5 (761.6–851.7) |

Repeated call after one untimed call on each molecule:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.4 | 0.10 (0.08–0.14) | 0.10 (0.08–0.13) | 0.23 (0.20–0.31) | 0.05 (0.05–0.08) | 5.40 (5.22–5.88) | 5.93 (5.63–6.32) | 7.85 (7.48–8.30) | 308.4 (303.9–347.5) |
| chematic 1.2.5 | 0.10 (0.07–0.13) | 0.08 (0.08–0.13) | 0.23 (0.20–0.27) | 0.05 (0.05–0.06) | 5.60 (5.25–6.80) | 5.98 (5.75–6.33) | 8.05 (7.66–8.51) | 311.9 (308.6–326.8) |
| chematic 1.2.6 | 0.09 (0.06–0.13) | 0.10 (0.07–0.15) | 0.24 (0.22–0.31) | 0.05 (0.05–0.06) | 5.39 (5.20–5.88) | 5.91 (5.70–6.35) | 8.03 (7.74–8.48) | 312.6 (307.7–324.7) |
| RDKit 2026.9.2 | 0.74 (0.67–0.84) | 0.45 (0.38–0.50) | 948.1 (865.8–1042.3) | 0.12 (0.11–0.16) | 32.7 (31.7–34.6) | 32.8 (32.3–34.4) | 41.1 (40.4–43.3) | 560.2 (551.1–587.5) |
| COSMolKit 0.6.4 | 0.48 (0.40–0.55) | 0.49 (0.37–0.56) | 889.5 (826.7–959.7) | 0.07 (0.06–0.10) | 19.5 (18.2–20.9) | 19.9 (19.0–20.9) | 23.8 (23.4–24.8) | 772.7 (762.3–828.7) |

The paired-ratio intervals in the JSON include 1.0 for every comparison of 1.2.6 with 1.2.4 or 1.2.5. **The three chematic releases are therefore not distinguishable in speed on this lane.** One exception is repeated QED: the 1.2.5/1.2.6 ratio is 0.92 (95% CI 0.86–0.97), which means 1.2.6 was slightly slower. The absolute difference is 0.01 ms per 1,000 molecules.

In the RDKit comparison, 1.2.6 won every block, with a 95% CI lower bound above 1, in 23 of 24 operation/mode lanes. The exception is first-use ring count: RDKit perceives rings during parsing, so its first call is 7.4× faster. In the parse-inclusive lanes, chematic was 2.1–17× faster than RDKit and 2.7–12× faster than COSMolKit. In the first-use lanes, COSMolKit was faster than chematic 1.2.6 on four operations: TPSA (ratio 0.91, CI 0.87–1.02, so not a demonstrated difference), Labute ASA (0.70), chiral Morgan r2 (0.78) and ring count (0.14). On repeated QED, chematic is about 3,900× faster than RDKit. This reflects chematic's per-molecule cache: the measured work differs, so this ratio is not evidence of a faster QED algorithm.

Whole-process peak RSS, including imports and all 8 operations, was 89.1 MiB for each chematic release, 117.0 MiB for RDKit and 136.7 MiB for COSMolKit. Raw block samples, agreement checks and paired ratios are in [the descriptor JSON](2026-11-28-v126-published-speed.json).

## MCS

The script is [`bench_published_mcs.py`](../scripts/benchmarks/bench_published_mcs.py) with `--release-set v126 --uniform-smarts`. It ran the same five cases as the v1.2.2 record in 20 rotating fresh-process blocks. All three chematic releases call `find_mcs_smarts_checked(bond_count_first=True)`. RDKit and COSMolKit return SMARTS. Validation after timing compares query predicates and input matches with RDKit.

All five packages produced RDKit-equivalent queries that matched every input in all 5 cases and all 20 blocks. No result was limited by the timeout.

The table shows the median time of the second, repeated search on prepared molecules, in µs.

| Package | Benzene/toluene | Triangle/chain | Three-input | Bicyclic | Fused aromatic |
|---|---:|---:|---:|---:|---:|
| chematic 1.2.4 | 9.6 | 4.9 | 5.3 | 313.0 | 11.5 |
| chematic 1.2.5 | 9.8 | 5.0 | 5.6 | 296.6 | 10.8 |
| chematic 1.2.6 | 9.2 | 5.1 | 5.3 | 293.2 | 11.0 |
| RDKit 2026.9.2 | 44.1 | 19.8 | 22.9 | 259.6 | 75.0 |
| COSMolKit 0.6.4 | 35.8 | 18.0 | 18.7 | 296.0 | 42.8 |

For the benzene/toluene case, the 10th–90th percentiles were 8.9–9.9 µs for 1.2.6, 42.5–47.9 µs for RDKit and 34.1–39.8 µs for COSMolKit. The paired median ratios of RDKit to 1.2.6 are 4.8×, 3.9×, 4.4×, 0.88× and 6.9× for the five cases. **On the bicyclic case 3, RDKit is about 12% faster.** COSMolKit is 3.5–3.9× slower on four cases and roughly equal on case 3 (0.98). Median import times were 94 ms for chematic 1.2.6, 26 ms for RDKit and 32 ms for COSMolKit. The parse of the five cases took 0.12 ms, 2.9 ms (including lazy initialization) and 0.88 ms respectively. The peak RSS field in this lane is not used on Linux: `ru_maxrss` carries over the forked parent's peak, and it reads 182.5 MiB for every arm. The five cases are a small set. Data are in [the MCS JSON](2026-11-28-v126-published-mcs-uniform.json).

## 3D: one conformer, ETKDG plus MMFF, with explicit outcomes

The new script [`bench_published_3d_lane.py`](../scripts/benchmarks/bench_published_3d_lane.py) (SHA-256 `14f18f9d…d19033`) sampled 300 SMILES with seed 20261128 from rows 1000–9999 of the same RDKit.js corpus. No 3D acceptance evaluation has used these rows before. In particular, this lane does not use the reserved COD set. Each (molecule, arm) runs in a fresh process with a hard deadline of 10 s, which includes interpreter start, and arm order rotates per molecule. The calls are:

- chematic: `add_hydrogens().etkdg_embed_multiple_confs_mmff_corrected(1, random_seed=42, max_mmff_iters=200)`. This API is common to all three releases.
- RDKit: `AddHs`, then ETKDGv3 (seed 42, one thread), then `MMFFOptimizeMolecule(maxIters=200)`.
- COSMolKit: `with_hydrogens().with_3d_conformer(random_seed=42, num_threads=1)`, then `with_mmff_optimized_conformers(max_iterations=200)`.

The same RDKit build scores all arms after timing. It assigns stereo from the 3D coordinates and compares it with the stereo declared in the SMILES. It also applies a UFF-reference screen: a bond is flagged if it is more than 50% off, an angle if it is more than 35° off, and a heavy-atom pair if it clashes. Before scoring, each arm's atom order and connectivity are checked against RDKit's `AddHs`. All arms passed that check.

| Outcome (of 300) | chematic 1.2.4 | chematic 1.2.5 | chematic 1.2.6 | RDKit 2026.9.2 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|
| Coordinates returned | 293 | 293 | 293 | 297 | 297 |
| Refused with an error | 4 | 4 | 4 | 0 | 2 |
| Embedding failed | 2 | 2 | 2 | 2 | 0 |
| Deadline reached | 1 | 1 | 1 | 1 | 1 |
| MMFF converged (status 0) | 192 | 192 | 192 | 193 | 181 |
| MMFF not converged in 200 iterations | 101 | 101 | 101 | 99 | 111 |
| MMFF unavailable, unoptimized coordinates (−1) | 0 | 0 | 0 | 5 | 5 |
| Passed the geometry screen | 291 | 291 | 291 | 294 | 294 |
| Declared stereo satisfied (of 56) | 54 | 54 | 54 | 55 | 55 |
| Declared stereo violated | 0 | 0 | 0 | 0 | 0 |
| Declared stereo unevaluable (no coordinates) | 2 | 2 | 2 | 1 | 1 |

| Embedding + MMFF time, ms (returned rows) | p10 | Median | p90 | p99 | Max | Mean |
|---|---:|---:|---:|---:|---:|---:|
| chematic 1.2.4 | 6.6 | 18.0 | 80.3 | 1326 | 2687 | 66.6 |
| chematic 1.2.5 | 6.3 | 17.7 | 82.2 | 1329 | 2736 | 67.3 |
| chematic 1.2.6 | 6.0 | 18.2 | 90.8 | 1408 | 2780 | 66.6 |
| RDKit 2026.9.2 | 19.6 | 33.7 | 109.4 | 1629 | 3075 | 89.3 |
| COSMolKit 0.6.4 | 19.6 | 34.6 | 106.4 | 1480 | 3359 | 90.2 |

The time excludes process start and adding hydrogens. Each percentile is over that arm's own returned rows (293 or 297), so the populations differ slightly.

**Where chematic loses rows:**

- **Four refusals (rows 7840, 1177, 9617 and 6287).** MMFF94 typing does not support Co, B (a boronic ester), Hg or Zn, and this API raises an error. RDKit and COSMolKit return unoptimized coordinates with status −1 for the same rows. Outside the timed lane, 1.2.6's `etkdg_embed_multiple_confs_mixed_checked_with_fallback` returned status −1 coordinates for all four. These rows are recoverable with that API, but 1.2.4 and 1.2.5 do not have it.
- **The two embedding failures** are the same rows for chematic and RDKit: a hexacoordinate Se and a large peptide. COSMolKit fails on them with an error.
- **The deadline** was reached by every arm on the same fullerene derivative.
- **The geometry screen** flagged one molecule for every arm, with 40 heavy-atom clashes, and one for an angle. RDKit and COSMolKit also show clashes on row 7840, which chematic refused.

On this lane, the three chematic releases returned identical outcomes. In speed, they cannot be told apart.

This lane uses one seed and one conformer, and it scores no crystal or reference geometry. It shows whether each toolkit returns usable coordinates, how fast, and whether declared stereo survives. It does not measure conformer quality. Only 56 of the 300 rows declare stereo. Per-row outcomes, errors and geometry counts are in [the 3D JSON](2026-11-28-v126-published-3d-lane.json).

## Reproduction

```sh
B=/path/to/workdir   # wheels in $B/wheels, one --target install per arm in $B/envs/<name>
python3 scripts/benchmarks/bench_python_speed_frontier.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --limit 1000 --blocks 20 --base-revision v1.2.5 \
  --older-wheel $B/wheels/chematic-1.2.4-*.whl --older-path $B/envs/chematic-1.2.4 \
  --baseline-wheel $B/wheels/chematic-1.2.5-*.whl --baseline-path $B/envs/chematic-1.2.5 \
  --candidate-wheel $B/wheels/chematic-1.2.6-*.whl --candidate-path $B/envs/chematic-1.2.6 \
  --rdkit-path $B/envs/rdkit-2026.9.2 --cosmolkit-path $B/envs/cosmolkit-0.6.4 --output speed.json
# RDKit installed in the interpreter that runs the next two commands
python scripts/benchmarks/bench_published_mcs.py --release-set v126 --uniform-smarts --blocks 20 \
  --wheel-dir $B/wheels --v124-path $B/envs/chematic-1.2.4 --v125-path $B/envs/chematic-1.2.5 \
  --v126-path $B/envs/chematic-1.2.6 --cosmolkit-path $B/envs/cosmolkit-0.6.4 --cosmolkit-version 0.6.4 --output mcs.json
PYTHONPATH=$B/envs/chematic-1.2.6 python scripts/benchmarks/bench_published_3d_lane.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --sample 300 --output 3d.json \
  --chematic-1.2.4-path $B/envs/chematic-1.2.4 --chematic-1.2.5-path $B/envs/chematic-1.2.5 \
  --chematic-1.2.6-path $B/envs/chematic-1.2.6 --cosmolkit-path $B/envs/cosmolkit-0.6.4
```
