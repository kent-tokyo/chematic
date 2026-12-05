# Published Python package comparison, v1.2.13, 2026-12-05

This record compares the published chematic **1.2.13** wheel with 1.2.12, 1.2.10,
RDKit 2026.9.3 and COSMolKit 0.6.5, on five lanes: descriptors and
fingerprints, substructure search, SMARTS sets, 3D and MCS. It replaces the
v1.2.6, v1.2.7, v1.2.8 and v1.2.10 comparison records, which remain in the
`v1.2.13` tag.

All wheels came from PyPI and ran on one host in one session, one lane after another:

| Arm | Wheel SHA-256 |
|---|---|
| chematic 1.2.10 | `324ea76e43c3e070f0cd4762c98c62df057c1f30e86251e0027979b732e6fdfa` |
| chematic 1.2.12 | `90913444faf8e8ffb3604e7ee388dd261cbedddbb2cc1aa452cc4b4bf7290980` |
| chematic 1.2.13 | `299c6ed65817ca7bc376550379bf97dfa2291420f3d9e15827365cde8a5b640e` |
| RDKit 2026.9.3 | `12543fa43e5aba0188e6bce9275cc9230cc93894fc161de6c50f5d7f31260a8d` |
| COSMolKit 0.6.5 | `a070f78f464022ec411c6eebcf0f8fb6cf7d914c859b66a7143c606aa560c79d` (abi3) |

**Host.** Shared Linux x86-64 cloud container (`Linux-6.18.44-fc-v1252-x86_64-with-glibc2.39`,
4 vCPUs), CPython 3.13.18, load average 0.1–1.9. Each arm was installed into its
own `--target` directory and ran in fresh processes. Host speed varies between
days, so **compare arms within this record only**.

## Summary

- **Accuracy.** On every lane, chematic 1.2.13 gives the same results as RDKit 2026.9.3,
  apart from the long-known NCI perchlorate edit difference (13 comparisons) and
  rows RDKit cannot parse. The 1,000-row descriptor lane has 0 mismatches for all 8 operations;
  the SMARTS-set lane returns the same 22,415 matching pairs in every arm.
- **Faster than RDKit on almost every timed operation.** Exceptions: the first ring count on a
  freshly parsed molecule (RDKit finds rings at parse time), the first
  `useChirality` query on ChEMBL (stereo perception is paid there) and `TautomerQuery`
  matching (below).
- **MCS bicyclic case:** chematic 1.2.13 is now 1.24× faster than RDKit (CI 1.17–1.37).
  In the v1.2.8 record RDKit was 14% faster on this case.
- **3D tail:** p99 1,049 ms against RDKit's 1,059 ms (v1.2.10: 2,255 ms against 896 ms).
  Median 18.7 ms against 39.0 ms. All arms return coordinates for 297 of 300 rows.
- **Regression: `TautomerQuery` is 2.5–2.7× slower in 1.2.13 than in 1.2.12** (ChEMBL match
  579 ms against 212 ms; build 10.2 ms against 2.9 ms). It is now slower than RDKit
  on match (579 against 338 ms on ChEMBL, 239 against 206 ms on NCI). The results still agree with RDKit on every
  evaluable comparison. The change between the two releases is the Kekulé-form
  `TautomerQuery` of [#1470](https://github.com/kent-tokyo/chematic/pull/1470).
- QED and MACCS are 2.0–2.8× faster than in 1.2.10 (from 1.2.12). The other
  operations are within noise between 1.2.12 and 1.2.13.

## Descriptors and fingerprints

[`bench_python_speed_frontier.py`](../scripts/benchmarks/bench_python_speed_frontier.py), rows 0–999 of the
[RDKit.js corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi), 8 operations, 20 blocks of
five fresh processes in rotating order. Older = 1.2.10, baseline = 1.2.12, candidate = 1.2.13.
All five arms agree on all 1,000 rows for all 8 operations (exact for
fingerprints, within 1e-9 for floats). Values are 20-block medians in ms per 1,000
molecules, with the 10th–90th percentile.

Parse plus operation:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.10 | 10.1 (9.3–14.2) | 10 (9.8–13.8) | 385.0 (364.4–452.0) | 11.3 (10.3–14) | 17.8 (16.6–24.5) | 42.9 (39.3–54) | 20.8 (19.5–28.4) | 453.9 (409.9–519.1) |
| chematic 1.2.12 | 9.11 (8.02–10.9) | 9.02 (8.06–10.8) | 186.1 (170.4–239.7) | 9.5 (8.56–13.6) | 15.1 (14–21.1) | 37.6 (34.6–43.1) | 17.8 (14.5–20.6) | 173.0 (143.1–203.2) |
| chematic 1.2.13 | 8.16 (7.61–12.8) | 8.23 (7.85–9.82) | 192.9 (174.7–214.6) | 9.33 (8.66–12.4) | 15 (14.1–20.2) | 37.4 (28.9–50.4) | 18 (13.9–22.3) | 177.1 (134.5–200.8) |
| RDKit 2026.9.3 | 169.7 (160.9–233.0) | 133.6 (112.7–167.7) | 1259 (1184–1388) | 160.5 (151.7–195.0) | 221.3 (197.2–259.6) | 215.3 (195.7–271.7) | 219.0 (184.0–262.4) | 965.1 (744.4–1043) |
| COSMolKit 0.6.5 | 124.0 (109.1–134.0) | 124.9 (107.0–149.7) | 1309 (1180–1512) | 124.5 (112.0–143.9) | 149.7 (125.7–170.3) | 153.8 (142.1–174.3) | 156.4 (142.1–187.9) | 1214 (1106–1388) |
First call on freshly parsed molecules:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.10 | 3.38 (3.25–4.28) | 3.27 (3–5.07) | 379.6 (352.6–451.1) | 4.72 (4.49–4.86) | 9.71 (9.02–11.3) | 33.2 (31.7–45.5) | 12.9 (12.3–14.8) | 437.7 (403.8–473.5) |
| chematic 1.2.12 | 3.23 (2.99–4.36) | 3.33 (2.98–3.89) | 175.3 (166.5–193.4) | 4.53 (4.02–6.1) | 9.63 (8.52–13.4) | 30.2 (28–44.1) | 12.5 (11.1–14.5) | 163.4 (138.9–197.1) |
| chematic 1.2.13 | 3.22 (2.73–3.79) | 3.23 (2.89–3.9) | 179.6 (167.9–213.5) | 4.27 (4.15–5.53) | 9.56 (8.81–11.7) | 30.5 (24.3–42.4) | 12.5 (9.96–14.7) | 164.2 (130.3–190.3) |
| RDKit 2026.9.3 | 7.15 (6.82–9.35) | 5.23 (4.81–6.51) | 1005 (880.7–1177) | 0.512 (0.464–0.684) | 40.1 (36–52.1) | 40.2 (38.2–51.1) | 52.3 (48.6–65.8) | 706.1 (604.5–811.8) |
| COSMolKit 0.6.5 | 2.87 (2.62–3.74) | 2.09 (1.98–2.89) | 1144 (1078–1391) | 0.536 (0.488–0.823) | 23.4 (21.5–30.6) | 24.7 (23–29.1) | 29.5 (28.6–34.6) | 1019 (888.3–1148) |
Repeated-call timings are in [the JSON](2026-12-05-v1213-published-speed.json).

## Substructure search

[`bench_published_search_lane.py`](../scripts/benchmarks/bench_published_search_lane.py), first 3,000 rows
after a seed-7 shuffle of the ChEMBL and NCI fixtures, 5 blocks. Outcomes for 1.2.13 against RDKit:

| Operation | ChEMBL: agree / differ / unevaluable | NCI: agree / differ / unevaluable |
|---|---|---|
| SMARTS match | 87,000 / 0 / 0 | 86,884 / 0 / 116 |
| Molecule-query match | 87,000 / 0 / 0 | 86,884 / 0 / 116 |
| Molecule-query match, `useChirality=True` | 60,000 / 0 / 0 | 59,920 / 0 / 80 |
| Delete | 18,000 / 0 / 0 | 17,970 / 6 / 24 |
| Replace | 17,997 + 3 order only / 0 / 0 | 17,969 + 1 order only / 6 / 24 |
| Side chains | 18,000 / 0 / 0 | 17,975 / 1 / 24 |
| SubstructLibrary | 30 / 0 / 0 | 30 / 0 / 0 |
| TautomerQuery | 45,000 / 0 / 0 | 44,940 / 0 / 60 |

No comparison was refused or failed. Unevaluable rows are the 4 NCI inputs RDKit does not
parse (chematic refuses one). All 13 NCI differences come from one perchlorate salt that
RDKit rewrites at parse time. 1.2.10 and 1.2.12 have the same outcomes. COSMolKit supports only SMARTS matching and agrees on it.

Times are 5-block medians in ms for all queries over all rows, with the 10th–90th percentile.

ChEMBL, 3,000 rows:

| Operation | chematic 1.2.10 | chematic 1.2.12 | chematic 1.2.13 | RDKit 2026.9.3 | COSMolKit 0.6.5 |
|---|---:|---:|---:|---:|---:|
| Parse | 78.5 (46.5–83.4) | 56.2 (43.6–70.7) | 49.6 (41–53.1) | 429 (408–466) | 564 (464–639) |
| SMARTS match | 322 (279–365) | 253 (233–290) | 261 (227–356) | 597 (566–705) | 853 (823–1061) |
| Molecule-query match | 313 (294–374) | 290 (273–307) | 295 (205–356) | 618 (572–771) | — |
| `useChirality=True` match, 20 queries | 395 (375–578) | 370 (300–462) | 385 (337–411) | 533 (428–628) | — |
| Delete | 1096 (721–1328) | 459 (329–594) | 443 (412–525) | 2160 (1708–2992) | — |
| Replace | 1561 (1435–1682) | 666 (572–919) | 685 (649–760) | 4757 (4416–5112) | — |
| Side chains | 412 (349–502) | 105 (96.1–195) | 129 (117–187) | 560 (496–698) | — |
| Library build | 519 (437–600) | 301 (230–321) | 261 (253–337) | 1028 (871–1142) | — |
| Library search, 30 queries | 82 (60–102) | 84 (54.8–113) | 70.9 (56.7–97) | 215 (212–231) | — |
| TautomerQuery build | 3.49 (3.24–4.65) | 2.89 (2.6–4.36) | 10.2 (9.24–12.1) | 39.2 (36.9–42.5) | — |
| TautomerQuery match | 265 (231–356) | 212 (189–379) | 579 (516–800) | 338 (321–370) | — |

NCI, 3,000 rows:

| Operation | chematic 1.2.10 | chematic 1.2.12 | chematic 1.2.13 | RDKit 2026.9.3 | COSMolKit 0.6.5 |
|---|---:|---:|---:|---:|---:|
| Parse | 53.6 (44.2–59.9) | 46.8 (45.4–56.2) | 43 (35.5–45.4) | 191 (145–233) | 214 (209–234) |
| SMARTS match | 182 (150–204) | 156 (138–181) | 152 (145–194) | 407 (357–423) | 533 (500–629) |
| Molecule-query match | 218 (196–255) | 182 (147–187) | 191 (163–211) | 441 (401–465) | — |
| `useChirality=True` match, 20 queries | 175 (137–227) | 154 (134–168) | 162 (148–189) | 298 (280–399) | — |
| Delete | 406 (357–437) | 161 (154–197) | 164 (159–166) | 1140 (1037–1192) | — |
| Replace | 579 (439–659) | 179 (143–204) | 187 (177–228) | 1633 (1493–1676) | — |
| Side chains | 130 (124–152) | 59.2 (48.5–68.4) | 61.3 (56.3–77.4) | 260 (253–280) | — |
| Library build | 202 (202–240) | 110 (95.4–121) | 111 (87–124) | 415 (407–517) | — |
| Library search, 30 queries | 41.3 (34.7–45.4) | 33.4 (30.4–42.5) | 35.8 (29.7–39.6) | 109 (89.3–150) | — |
| TautomerQuery build | 2.7 (2.18–3) | 2.11 (2.01–2.41) | 8.75 (8.16–10.9) | 36.7 (34.8–48.9) | — |
| TautomerQuery match | 110 (85.5–123) | 93.9 (75.8–112) | 239 (210–301) | 206 (198–264) | — |

## SMARTS sets

[`bench_published_smarts_set.py`](../scripts/benchmarks/bench_published_smarts_set.py): 946 SMARTS shipped
in the RDKit wheel (PAINS, functional groups, R. Lewis) against 3,000 molecules, 5 blocks, one thread.
Every arm returned the same 22,415 matching pairs (digest `de04d8f3…`), identical to RDKit.

| Arm | Match time, ms |
|---|---:|
| chematic 1.2.13 `SmartsSet` | 699 (630–782) |
| chematic 1.2.12 `SmartsSet` | 804 (741–879) |
| chematic 1.2.10 `SmartsSet` | 771 (612–945) |
| chematic 1.2.13 per-pair `SmartsQuery.matches` | 1,429 (1,313–1,561) |
| RDKit 2026.9.3 `HasSubstructMatch` loop | 12,089 (11,701–12,808) |
| COSMolKit 0.6.5 | 15,066 (13,830–15,947) |

## 3D: one conformer, ETKDG plus MMFF94

[`bench_published_3d_lane.py`](../scripts/benchmarks/bench_published_3d_lane.py), 300 rows sampled from rows
1,000–9,999 of the RDKit.js corpus, seed 42, 10 s deadline. Times exclude process start and adding hydrogens.

| Arm | ok / embed failed / timeout | Stereo satisfied | MMFF converged | p10 | median | p90 | p99 | mean (ms) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.10 | 297 / 2 / 1 | 55 of 56 | 192 | 8.0 | 22.7 | 97.3 | 1,796 | 85.6 |
| chematic 1.2.12 | 297 / 2 / 1 | 55 of 56 | 192 | 7.7 | 18.4 | 71.7 | 806 | 51.2 |
| chematic 1.2.13 | 297 / 2 / 1 | 55 of 56 | 196 | 7.5 | 18.7 | 70.2 | 1,049 | 53.6 |
| chematic 1.2.13 fallback API | 297 / 2 / 1 | 55 of 56 | 196 | 7.2 | 19.5 | 73.6 | 975 | 52.0 |
| RDKit 2026.9.3 | 297 / 2 / 1 | 55 of 56 | 193 | 22.9 | 39.0 | 114.6 | 1,059 | 82.1 |
| COSMolKit 0.6.5 | 297 / 2 errors / 1 | 55 of 56 | 187 | 24.1 | 43.7 | 132.1 | 1,671 | 109.0 |

The losses are the same rows in every arm. This lane scores no reference geometry and does not measure conformer quality.

## MCS

[`bench_published_mcs.py`](../scripts/benchmarks/bench_published_mcs.py) `--release-set v1213 --uniform-smarts`,
five cases, 40 rotating fresh-process blocks. Every arm produced RDKit-equivalent queries that
matched every input in all cases and blocks. Median repeated search on prepared molecules, µs:

| Arm | Benzene/toluene | Triangle/chain | Three-input | Bicyclic | Fused aromatic |
|---|---:|---:|---:|---:|---:|
| chematic 1.2.10 | 13.2 | 7.8 | 8.5 | 284.9 | 17.7 |
| chematic 1.2.12 | 11.5 | 6.2 | 7.2 | 262.8 | 15.1 |
| chematic 1.2.13 | 12.7 | 6.7 | 7.5 | 277.9 | 15.4 |
| RDKit 2026.9.3 | 68.6 | 28.1 | 30.4 | 350.8 | 104.6 |
| COSMolKit 0.6.5 | 43.7 | 23.0 | 22.2 | 368.4 | 59.4 |

Paired median ratio, competitor ÷ 1.2.13: RDKit 5.1×, 3.8×, 3.8×, 1.24× (CI 1.17–1.37), 6.5×;
COSMolKit 3.9×, 3.7×, 3.1×, 1.38×, 4.1×. The 1.2.10 and 1.2.12 intervals include 1 on all five cases.

## Data and reproduction

Raw data: [speed](2026-12-05-v1213-published-speed.json), [search ChEMBL](2026-12-05-v1213-published-search-chembl.json),
[search NCI](2026-12-05-v1213-published-search-nci.json), [SMARTS sets](2026-12-05-v1213-published-smarts-set.json),
[3D](2026-12-05-v1213-published-3d-lane.json), [MCS](2026-12-05-v1213-published-mcs-uniform.json).
The scripts gained arm names for 1.2.12 and 1.2.13 and the `v1213` MCS release set; nothing else changed.

```sh
B=/path/to/workdir   # wheels in $B/wheels, one --target install per arm in $B/envs/<name>
E=$B/envs           # RDKit 2026.9.3 also installed in the interpreter that runs these commands
python3 scripts/benchmarks/bench_python_speed_frontier.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --limit 1000 --blocks 20 --base-revision v1.2.12 \
  --older-wheel $B/wheels/chematic-1.2.10-*.whl --older-path $E/chematic-1.2.10 \
  --baseline-wheel $B/wheels/chematic-1.2.12-*.whl --baseline-path $E/chematic-1.2.12 \
  --candidate-wheel $B/wheels/chematic-1.2.13-*.whl --candidate-path $E/chematic-1.2.13 \
  --rdkit-path $E/rdkit-2026.9.3 --cosmolkit-path $E/cosmolkit-0.6.5 --output speed.json
ARMS="--chematic-1.2.10-path $E/chematic-1.2.10 --chematic-1.2.12-path $E/chematic-1.2.12 \
  --chematic-1.2.13-path $E/chematic-1.2.13 --cosmolkit-path $E/cosmolkit-0.6.5"
for corpus in chembl_accuracy_corpus_4999 nci_first_5k_smiles_only; do
  python3 scripts/benchmarks/bench_published_search_lane.py --corpus scripts/fixtures/$corpus.smi \
    --limit 3000 --blocks 5 --arms chematic-1.2.10,chematic-1.2.12,chematic-1.2.13,rdkit,cosmolkit \
    --rdkit-path $E/rdkit-2026.9.3 $ARMS --output search-$corpus.json
done
python3 scripts/benchmarks/bench_published_smarts_set.py --rdkit-data $E/rdkit-2026.9.3/rdkit/Data \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --limit 3000 --blocks 5 \
  --arm chematic-1.2.13-set=$E/chematic-1.2.13 --arm chematic-1.2.13-pair=$E/chematic-1.2.13 \
  --arm chematic-1.2.12-set=$E/chematic-1.2.12 --arm chematic-1.2.10-set=$E/chematic-1.2.10 \
  --arm rdkit=$E/rdkit-2026.9.3 --arm cosmolkit=$E/cosmolkit-0.6.5 --output smarts-set.json
PYTHONPATH=$E/chematic-1.2.13 python3 scripts/benchmarks/bench_published_3d_lane.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --sample 300 --output 3d.json \
  --arms chematic-1.2.10,chematic-1.2.12,chematic-1.2.13,chematic-1.2.13-fallback,rdkit,cosmolkit \
  $ARMS --rdkit-path $E/rdkit-2026.9.3
python3 scripts/benchmarks/bench_published_mcs.py --release-set v1213 --uniform-smarts --blocks 40 \
  --wheel-dir $B/wheels --v1210-path $E/chematic-1.2.10 --v1212-path $E/chematic-1.2.12 \
  --v1213-path $E/chematic-1.2.13 --cosmolkit-path $E/cosmolkit-0.6.5 --cosmolkit-version 0.6.5 --output mcs.json
```
