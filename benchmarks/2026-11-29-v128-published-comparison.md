# Published Python package comparison, v1.2.8, 2026-11-29

This record compares the published chematic 1.2.8 wheel with the two previous
releases and two competitors. It uses the same inputs and protocol as the
[v1.2.7 record](2026-11-29-v127-published-comparison.md). Two lanes are new:

- The search lane adds `useChirality=True` molecule queries.
- The 3D lane adds the 1.2.8 default, which now returns unoptimized coordinates when MMFF94 cannot type a molecule.

All five wheels came from PyPI and ran on the same host in the same session:

| Arm | Wheel | SHA-256 |
|---|---|---|
| chematic 1.2.6 | `chematic-1.2.6-cp313-cp313-manylinux2014_x86_64…whl` | `95a2746c143f8af87f80dd2e21d565d96cb5adce441ca1b7228d0dac73f821fd` |
| chematic 1.2.7 | `chematic-1.2.7-cp313-cp313-manylinux2014_x86_64…whl` | `36f7292065b8216e9e3e9b07cfd135ca9467b0af58f819b8b76e109fe18eaff5` |
| chematic 1.2.8 | `chematic-1.2.8-cp313-cp313-manylinux2014_x86_64…whl` | `83d89412d5d7547a2831f485a9ed1329487ccc1645d1dbd21c676ac03ca1212b` |
| RDKit 2026.9.2 | `rdkit-2026.9.2-cp313-cp313-manylinux_2_28_x86_64.whl` | `d01598fffdcd48088661c57f97ba333d45ac5fd57ef69f649fd46eb5cb2453db` |
| COSMolKit 0.6.4 | `cosmolkit-0.6.4-cp313-cp313-manylinux_2_17_x86_64…whl` | `f9080e2a7a106e678472bd81cb2caf58d37592df7bdd049041643de069d95d30` |

**Host.** The host was a shared Linux x86-64 cloud container (`Linux-6.18.44-fc-v880-x86_64-with-glibc2.39`, 4 vCPUs) running CPython 3.13.18.

- Each arm was installed into its own `--target` directory and ran in fresh processes.
- The lanes ran one after another, and the load average stayed between 0.2 and 1.9.
- RDKit 2026.9.2 and COSMolKit 0.6.4 were still the latest releases on PyPI.
- The container restarted once during the descriptor lane, after block 7 of 20. The lane was resumed with `--resume`, which checks the saved raw blocks before it reuses them.
- This host was faster than the one in the v1.2.7 record. RDKit parse plus TPSA, for example, took 139 ms here and 164 ms there. **Compare arms within this record only.**

Each lane reports failures, refusals, timeouts and unevaluable rows as counts. Timings are reported as distributions.

## Summary

- **Descriptors and fingerprints:** 1.2.6, 1.2.7 and 1.2.8 produce identical outputs. All three agree with RDKit on 1,000 of 1,000 rows for all 8 operations. Against 1.2.7, every paired-ratio 95% interval includes 1.0. Against 1.2.6, three intervals exclude 1.0, and in each of them 1.2.8 is slightly slower: by at most 2% on two operations, and by 0.04 ms per 1,000 molecules on repeated QED.
- **Search:**
  - On 3,000 ChEMBL and 3,000 NCI rows, published 1.2.8 matches RDKit on every SMARTS, molecule-query and `SubstructLibrary` comparison.
  - **The new `useChirality=True` lane agrees on all 60,000 ChEMBL and 59,920 NCI comparisons**, but takes 7–8× as long as RDKit (see below).
  - `TautomerQuery` differences on NCI fell from 33 in 1.2.7 to 6, because the oxime/nitroso rule is now in place. The remaining 6 NCI differences and the 1 ChEMBL difference are all nitroalkenes.
  - The other search operations take 1.5–4.4× less time than RDKit, by median.
- **3D:** the default call (`etkdg_embed_multiple_confs_mmff_corrected`) now returns coordinates for **297 of 300** rows, up from 293 in 1.2.7. That equals RDKit, COSMolKit and the fallback API. Declared stereo is satisfied on 55 of 56 rows, also the same as RDKit. Its median time is 18.6 ms; RDKit's is 33.4 ms.
- **MCS:** all five packages give RDKit-equivalent results on all 5 cases. 1.2.8 timings are indistinguishable from 1.2.7. The MCS undersize fix (#1371) is not in 1.2.8.

## Descriptors and fingerprints

The script is [`bench_python_speed_frontier.py`](../scripts/benchmarks/bench_python_speed_frontier.py), with the same protocol as before:

- input: rows 0–999 of the pinned [RDKit.js corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) (SHA-256 `f48777e9…eee95f`);
- 8 operations;
- 20 blocks of five fresh processes, in rotating order;
- `--base-revision v1.2.7`, with 1.2.6 as the older arm, 1.2.7 as the baseline and 1.2.8 as the candidate.

**Accuracy.** chematic 1.2.6, 1.2.7 and 1.2.8 agreed with RDKit on all 1,000 rows for all 8 operations, with 0 mismatches. All five arms produced the same output hash (`8e8cc509…`). The comparison is exact for fingerprints and within 1e-9 for floats.

**Speed.** The values are 20-block medians in milliseconds per 1,000 molecules, with the 10th–90th percentile in parentheses.

Parse plus operation:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.6 | 8.27 (8.14–9.34) | 8.39 (8.12–8.68) | 277.3 (274.5–300.5) | 9.08 (8.04–9.58) | 14.2 (13.4–15.0) | 33.9 (32.6–37.1) | 17.0 (16.6–19.2) | 346.1 (337.2–376.8) |
| chematic 1.2.7 | 8.33 (7.82–9.59) | 8.48 (8.06–9.43) | 280.4 (275.4–321.1) | 9.27 (8.92–11.3) | 14.5 (14.0–19.6) | 34.8 (33.5–43.0) | 17.4 (16.6–23.5) | 340.4 (335.0–410.4) |
| chematic 1.2.8 | 8.38 (8.23–8.69) | 8.54 (8.38–9.43) | 284.5 (275.7–334.2) | 9.09 (8.02–9.77) | 14.5 (14.0–15.7) | 35.1 (33.8–37.2) | 17.1 (16.7–18.6) | 342.2 (336.9–355.9) |
| RDKit 2026.9.2 | 139.2 (134.0–150.0) | 105.7 (103.3–115.0) | 1119.2 (1046.8–1205.4) | 133.7 (127.9–138.3) | 171.2 (165.6–174.2) | 172.0 (166.8–192.2) | 181.8 (177.1–202.4) | 731.1 (717.5–837.7) |
| COSMolKit 0.6.4 | 100.5 (99.4–112.1) | 100.0 (98.6–117.7) | 988.1 (953.4–1079.1) | 99.2 (97.9–101.8) | 119.7 (117.0–123.3) | 119.3 (117.5–131.3) | 124.7 (123.0–128.8) | 952.2 (898.7–1018.8) |

First call on freshly parsed molecules:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.6 | 2.88 (2.74–3.27) | 2.69 (2.55–2.87) | 269.2 (264.7–306.1) | 3.75 (3.61–4.33) | 7.80 (7.67–8.35) | 27.1 (26.2–28.3) | 10.8 (10.5–11.3) | 330.1 (326.6–424.7) |
| chematic 1.2.7 | 2.91 (2.73–3.23) | 2.73 (2.47–3.12) | 274.4 (265.7–304.3) | 3.80 (3.64–4.74) | 7.98 (7.68–9.28) | 27.7 (26.8–35.9) | 11.0 (10.6–13.4) | 331.4 (326.2–363.4) |
| chematic 1.2.8 | 2.95 (2.81–3.82) | 2.72 (2.62–3.00) | 273.0 (268.8–302.4) | 3.81 (3.62–4.11) | 7.97 (7.77–8.33) | 27.3 (26.7–28.3) | 11.0 (10.6–11.4) | 333.7 (327.9–344.2) |
| RDKit 2026.9.2 | 6.57 (6.27–6.84) | 4.78 (4.36–5.21) | 950.5 (869.9–1001.0) | 0.48 (0.45–0.54) | 33.3 (32.7–34.3) | 33.5 (33.1–35.6) | 42.2 (40.9–44.2) | 578.5 (562.8–611.3) |
| COSMolKit 0.6.4 | 2.64 (2.31–3.54) | 1.87 (1.76–2.09) | 862.8 (843.9–925.4) | 0.51 (0.44–0.62) | 19.8 (18.8–21.9) | 21.0 (19.8–24.0) | 25.1 (24.4–25.8) | 779.4 (771.4–842.8) |

Repeated call after one untimed call on each molecule:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.6 | 0.10 (0.08–0.11) | 0.10 (0.07–0.14) | 0.22 (0.17–0.25) | 0.05 (0.05–0.07) | 5.49 (5.29–5.99) | 6.01 (5.73–6.25) | 7.99 (7.80–8.27) | 320.3 (310.6–379.0) |
| chematic 1.2.7 | 0.10 (0.08–0.15) | 0.11 (0.08–0.14) | 0.24 (0.20–0.28) | 0.05 (0.05–0.08) | 5.60 (5.35–6.41) | 6.13 (5.79–7.97) | 8.11 (7.91–11.3) | 313.5 (310.6–367.5) |
| chematic 1.2.8 | 0.11 (0.09–0.14) | 0.10 (0.09–0.14) | 0.26 (0.24–0.28) | 0.06 (0.05–0.08) | 5.60 (5.38–6.45) | 6.11 (5.85–6.32) | 8.13 (8.00–8.49) | 316.0 (311.7–333.6) |
| RDKit 2026.9.2 | 0.75 (0.70–0.78) | 0.43 (0.38–0.47) | 973.5 (900.3–1089.8) | 0.11 (0.10–0.16) | 32.8 (32.1–35.2) | 32.9 (32.4–33.6) | 42.1 (41.2–56.4) | 570.3 (561.6–612.2) |
| COSMolKit 0.6.4 | 0.46 (0.41–0.56) | 0.47 (0.43–0.67) | 874.5 (846.9–934.1) | 0.07 (0.06–0.12) | 19.2 (18.6–20.1) | 20.1 (19.3–23.2) | 24.2 (23.5–24.5) | 799.6 (769.2–835.5) |

**1.2.8 against 1.2.7:** every paired-ratio 95% interval includes 1.0.

**1.2.8 against 1.2.6:** three intervals exclude 1.0, and in all three 1.2.8 is slower. The values are 1.2.6's time divided by 1.2.8's time.

| Lane | Ratio | 95% CI | What it means |
|---|---:|---|---|
| Parse plus TPSA | 0.982 | 0.973–0.994 | 1.2.8 is about 2% slower |
| Parse plus QED | 0.984 | 0.933–0.998 | 1.2.8 is about 2% slower |
| Repeated QED | 0.851 | 0.78–0.91 | 1.2.8 is 0.04 ms slower per 1,000 molecules |

**Against RDKit,** 1.2.8 was 2.2–16.6× faster in the parse-inclusive lanes, and every interval was above 1. In the first-call lanes, RDKit was faster on ring count, at 0.13× chematic's time, because it perceives rings during parsing.

**Against COSMolKit,** 1.2.8 was 2.7–12.2× faster in the parse-inclusive lanes. In the first-call lanes, COSMolKit was faster on four operations:

| First-call operation | COSMolKit time ÷ 1.2.8 time |
|---|---:|
| TPSA | 0.88 |
| Labute ASA | 0.70 |
| Chiral Morgan r2 | 0.77 |
| Ring count | 0.13 |

The repeated-QED ratio against RDKit is about 3,800×. That comes from chematic's per-molecule cache, so it is not evidence of a faster QED algorithm.

Whole-process peak RSS, including imports and all 8 operations, was 90.0 MiB for each chematic release, 114.2 MiB for RDKit and 134.8 MiB for COSMolKit. Raw block samples, agreement checks and paired ratios are in [the descriptor JSON](2026-11-29-v128-published-speed.json).

## Search: SMARTS, molecule queries, chirality, edits, SubstructLibrary and TautomerQuery

The script is [`bench_published_search_lane.py`](../scripts/benchmarks/bench_published_search_lane.py) (SHA-256 `b0a731f6…61447b`). It now takes `--arms` and has a new operation, `mol_match_chiral`, which runs 20 molecule queries:

- 12 tetrahedral queries, each with its enantiomer;
- 6 E/Z queries, each with its double-bond flip;
- 2 controls with no stereo (`c1ccccc1` and `C=O`).

The chematic call is `mol_substruct_matches(mol, query, True, 100000, use_chirality=True)`. The RDKit call is `GetSubstructMatches(query, useChirality=True, maxMatches=100000)`. Only chematic 1.2.8 and RDKit support it.

The other queries, inputs and comparison rules are unchanged from the v1.2.7 record. The inputs are the first 3,000 rows, after a seed-7 shuffle, of [`chembl_accuracy_corpus_4999.smi`](../scripts/fixtures/chembl_accuracy_corpus_4999.smi) and of [`nci_first_5k_smiles_only.smi`](../scripts/fixtures/nci_first_5k_smiles_only.smi). Each corpus ran 5 blocks in rotating arm order.

**Outcomes for published chematic 1.2.8 against RDKit 2026.9.2:**

| Operation | ChEMBL: agree / differ / refused·failed / unevaluable | NCI: agree / differ / refused·failed / unevaluable |
|---|---|---|
| SMARTS match | 87,000 / 0 / 0 / 0 | 86,884 / 0 / 0 / 116 |
| Molecule-query match | 87,000 / 0 / 0 / 0 | 86,884 / 0 / 0 / 116 |
| **Molecule-query match, `useChirality=True`** | **60,000 / 0 / 0 / 0** | **59,920 / 0 / 0 / 80** |
| Delete | 18,000 / 0 / 0 / 0 | 17,970 / 6 / 0 / 24 |
| Replace | 17,997 + 3 order only / 0 / 0 / 0 | 17,969 + 1 order only / 6 / 0 / 24 |
| Side chains | 18,000 / 0 / 0 / 0 | 17,975 / 1 / 0 / 24 |
| SubstructLibrary (queries) | 30 / 0 / 0 / 0 over 3,000 rows | 30 / 0 / 0 / 0 over 2,996 rows |
| TautomerQuery | 44,999 / 1 / 0 / 0 | **44,934 / 6** / 0 / 60 |

- **Unevaluable** rows are the 4 NCI inputs that RDKit 2026.9.2 does not parse, times the number of queries. chematic also refuses one of those 4.
- **Edits:** the 13 NCI edit differences are the same as in 1.2.7. They all come from one perchlorate salt that RDKit rewrites at parse time.
- **TautomerQuery:** 1.2.7 differed from RDKit on 33 NCI comparisons with the oxime query `CC=NO`. 1.2.8 adds the oxime/nitroso rule and differs on 6. Those 6 NCI targets and the single ChEMBL target are all conjugated nitroalkenes (`C=C–[N+](=O)[O-]`), which RDKit's tautomers of `CC=NO` reach and chematic's do not.
- chematic 1.2.6, 1.2.7 and COSMolKit 0.6.4 matched RDKit on every evaluable SMARTS comparison. chematic 1.2.7's outcomes for the other operations are the same as in the v1.2.7 record.

**Speed.** The values are 5-block medians in milliseconds for the whole corpus (all queries times all rows), with the 10th–90th percentile in parentheses. Parsing is timed separately.

ChEMBL, 3,000 rows:

| Operation | chematic 1.2.6 | chematic 1.2.7 | chematic 1.2.8 | RDKit 2026.9.2 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|
| Parse | 46.6 (46.4–56.0) | 48.3 (45.8–55.6) | 47.6 (46.3–57.5) | 372.0 (334.6–421.6) | 453.6 (374.2–689.7) |
| SMARTS match | 255.7 (214.4–271.2) | 247.2 (223.7–261.7) | 239.2 (225.0–328.6) | 589.8 (526.7–648.3) | 773.5 (734.6–809.5) |
| Molecule-query match | — | 268.7 (244.1–272.4) | 273.9 (229.3–362.3) | 604.2 (563.8–689.9) | — |
| **`useChirality=True` match, 20 queries** | — | — | **3640.1 (3577.6–3828.8)** | **453.2 (395.9–469.4)** | — |
| Delete | — | 716.2 (686.4–807.3) | 680.8 (672.5–745.5) | 1889.9 (1816.6–1899.9) | — |
| Replace | — | 1208.5 (1151.5–1311.9) | 1182.0 (1173.3–1328.3) | 3883.6 (3818.4–4153.7) | — |
| Side chains | — | 313.1 (297.3–347.5) | 308.7 (294.3–448.8) | 452.3 (432.8–605.4) | — |
| Library build | — | 368.2 (358.3–418.1) | 367.2 (353.2–432.2) | 740.5 (708.9–965.0) | — |
| Library search, 30 queries | — | 58.0 (45.2–69.6) | 51.1 (46.3–62.0) | 222.9 (196.2–253.4) | — |
| TautomerQuery match | — | 187.3 (171.0–236.2) | 187.8 (175.7–212.3) | 329.0 (291.9–363.8) | — |

NCI, 3,000 rows:

| Operation | chematic 1.2.6 | chematic 1.2.7 | chematic 1.2.8 | RDKit 2026.9.2 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|
| Parse | 45.9 (44.7–47.9) | 46.8 (44.9–61.5) | 44.6 (43.7–49.9) | 164.9 (157.0–183.7) | 176.0 (167.4–200.1) |
| SMARTS match | 159.0 (142.8–166.8) | 162.0 (149.5–183.9) | 154.7 (132.2–166.0) | 370.1 (332.2–395.7) | 534.2 (454.5–556.0) |
| Molecule-query match | — | 169.3 (159.3–217.4) | 180.7 (157.3–197.5) | 364.8 (333.1–373.1) | — |
| **`useChirality=True` match, 20 queries** | — | — | **1883.2 (1859.8–2081.3)** | **254.1 (208.2–295.6)** | — |
| Delete | — | 333.0 (314.9–370.1) | 323.6 (317.0–381.0) | 986.9 (911.6–1012.6) | — |
| Replace | — | 421.0 (416.6–485.7) | 423.5 (400.1–457.9) | 1310.3 (1276.4–1342.4) | — |
| Side chains | — | 115.7 (103.8–145.9) | 103.7 (102.7–107.3) | 225.1 (206.9–247.4) | — |
| Library build | — | 164.8 (162.2–173.2) | 164.3 (163.0–168.3) | 348.2 (335.4–410.8) | — |
| Library search, 30 queries | — | 37.6 (31.1–45.9) | 35.0 (30.8–35.5) | 103.1 (87.5–106.3) | — |
| TautomerQuery match | — | 114.2 (90.6–126.0) | 89.3 (86.7–132.9) | 200.9 (190.9–281.1) | — |

- **The `useChirality=True` path is the one place where 1.2.8 is clearly slower than RDKit: 8.0× on ChEMBL and 7.4× on NCI.**
  - The 2 control queries with no stereo take 1.1–1.8× as long as without `use_chirality`.
  - The 18 stereo-bearing queries take about 19× as long. For example, `C[C@H](N)C=O` over the 3,000 ChEMBL rows took 178 ms with `use_chirality=True` and 9.5 ms without, in a separate check on the same install.
  - So the cost is in the chirality path, not in matching itself. It is a follow-up for a later release.
- For every other search operation, RDKit took 1.5–4.4× as long as chematic 1.2.8, by median ratio.
- COSMolKit took 3.2–3.5× as long for SMARTS matching.
- The three chematic releases are not distinguishable in the operations they share.
- This lane has only 5 blocks and reports no paired confidence intervals, so treat ratios below about 1.3× as unconfirmed.

Per-block timings, outcome counts and the first differing examples are in the [ChEMBL](2026-11-29-v128-published-search-chembl.json) and [NCI](2026-11-29-v128-published-search-nci.json) JSON files.

## MCS

The script is [`bench_published_mcs.py`](../scripts/benchmarks/bench_published_mcs.py) (SHA-256 `b6ee200b…55ad1d`), with the new `--release-set v128` and `--uniform-smarts`. It ran the same five cases in 40 rotating fresh-process blocks. All five packages produced RDKit-equivalent queries that matched every input in all 5 cases and all 40 blocks. No result was limited by the timeout.

The table shows the median time of the second, repeated search on prepared molecules, in µs.

| Package | Benzene/toluene | Triangle/chain | Three-input | Bicyclic | Fused aromatic |
|---|---:|---:|---:|---:|---:|
| chematic 1.2.6 | 9.8 | 5.0 | 5.5 | 325.9 | 12.8 |
| chematic 1.2.7 | 9.8 | 5.3 | 5.5 | 316.8 | 12.1 |
| chematic 1.2.8 | 10.0 | 5.3 | 5.5 | 316.5 | 11.5 |
| RDKit 2026.9.2 | 47.3 | 20.5 | 23.0 | 273.8 | 76.7 |
| COSMolKit 0.6.4 | 35.5 | 18.2 | 18.2 | 301.1 | 44.0 |

The paired median ratios, each a competitor's time divided by 1.2.8's time, are below. A value above 1 means 1.2.8 was faster.

| Case | RDKit ÷ 1.2.8 | COSMolKit ÷ 1.2.8 |
|---|---:|---:|
| Benzene/toluene | 4.7× | 3.6× |
| Triangle/chain | 4.0× | 3.4× |
| Three-input | 4.3× | 3.4× |
| Bicyclic | 0.86× (CI 0.82–0.89) | 0.95× (CI 0.86–1.01) |
| Fused aromatic | 6.7× | 3.8× |

- **On the bicyclic case, RDKit is about 14% faster**, as in earlier records.
- 1.2.7/1.2.8 intervals include 1 on all five cases.
- 1.2.6/1.2.8 intervals include 1 on four cases. On the triangle/chain case the ratio is 0.95 (CI 0.87–0.99), about 0.3 µs.
- The five cases are a small set.

Raw blocks are in [the MCS JSON](2026-11-29-v128-published-mcs-uniform.json).

## 3D: one conformer, ETKDG plus MMFF, with explicit outcomes

The script [`bench_published_3d_lane.py`](../scripts/benchmarks/bench_published_3d_lane.py) (SHA-256 `eb220ac4…8a53b3`) is unchanged except for two new arm names, `chematic-1.2.8` and `chematic-1.2.8-fallback`. Everything else is the same as in the v1.2.7 record:

- the sample: 300 SMILES drawn with seed 20261128 from rows 1000–9999 of the RDKit.js corpus;
- the deadline: 10 s, including interpreter start;
- the RDKit scoring and the calls.

Every arm passed the atom-order and connectivity check.

| Outcome (of 300) | 1.2.6 | 1.2.7 | 1.2.7 fallback API | **1.2.8 default** | 1.2.8 fallback API | RDKit 2026.9.2 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Coordinates returned | 293 | 293 | 297 | **297** | 297 | 297 | 297 |
| Refused with an error | 4 | 4 | 0 | **0** | 0 | 0 | 2 |
| Embedding failed | 2 | 2 | 2 | 2 | 2 | 2 | 0 |
| Deadline reached | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| MMFF converged (status 0) | 192 | 192 | 192 | 192 | 192 | 193 | 181 |
| MMFF not converged in 200 iterations | 101 | 101 | 101 | 101 | 101 | 99 | 111 |
| MMFF unavailable, unoptimized coordinates (−1) | 0 | 0 | 4 | **4** | 4 | 5 | 5 |
| Passed the geometry screen | 291 | 291 | 294 | **294** | 294 | 294 | 294 |
| Declared stereo satisfied (of 56) | 54 | 54 | 55 | **55** | 55 | 55 | 55 |
| Declared stereo violated | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Declared stereo unevaluable (no coordinates) | 2 | 2 | 1 | 1 | 1 | 1 | 1 |

| Embedding + MMFF time, ms (returned rows) | p10 | Median | p90 | p99 | Max | Mean |
|---|---:|---:|---:|---:|---:|---:|
| chematic 1.2.6 | 6.4 | 18.3 | 80.7 | 1359 | 3069 | 69.6 |
| chematic 1.2.7 | 6.4 | 18.6 | 78.2 | 1388 | 3331 | 69.7 |
| chematic 1.2.7 fallback API | 6.4 | 18.1 | 89.8 | 1377 | 3332 | 69.3 |
| chematic 1.2.8 default | 6.4 | 18.6 | 80.6 | 1335 | 3172 | 68.1 |
| chematic 1.2.8 fallback API | 6.0 | 19.3 | 81.0 | 1371 | 3240 | 68.7 |
| RDKit 2026.9.2 | 19.6 | 33.4 | 111.1 | 1364 | 3211 | 89.8 |
| COSMolKit 0.6.4 | 19.9 | 36.3 | 110.8 | 1544 | 3188 | 89.1 |

The time excludes process start and adding hydrogens. Each percentile is over that arm's own returned rows (293 or 297).

- **The 1.2.8 default call now returns the four MMFF-untyped rows** that 1.2.7 refused. They are rows 7840, 1177, 9617 and 6287, which contain Co, B, Hg and Zn. Each comes back with status −1 and stereo-checked ETKDG coordinates, as RDKit, COSMolKit and the fallback API return them.
- On all 300 rows, the 1.2.8 default and the 1.2.8 fallback API return the same outcome, status and energy.
- The remaining losses are the same for chematic and RDKit: two embedding failures and one fullerene derivative that reached the deadline in every arm.

This lane uses one seed and one conformer, and it scores no crystal or reference geometry. It does not measure conformer quality. Per-row outcomes are in [the 3D JSON](2026-11-29-v128-published-3d-lane.json).

## Reproduction

```sh
B=/path/to/workdir   # wheels in $B/wheels, one --target install per arm in $B/envs/<name>
python3 scripts/benchmarks/bench_python_speed_frontier.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --limit 1000 --blocks 20 --base-revision v1.2.7 \
  --older-wheel $B/wheels/chematic-1.2.6-*.whl --older-path $B/envs/chematic-1.2.6 \
  --baseline-wheel $B/wheels/chematic-1.2.7-*.whl --baseline-path $B/envs/chematic-1.2.7 \
  --candidate-wheel $B/wheels/chematic-1.2.8-*.whl --candidate-path $B/envs/chematic-1.2.8 \
  --rdkit-path $B/envs/rdkit-2026.9.2 --cosmolkit-path $B/envs/cosmolkit-0.6.4 --output speed.json
# RDKit installed in the interpreter that runs the remaining commands
ARMS="--chematic-1.2.6-path $B/envs/chematic-1.2.6 --chematic-1.2.7-path $B/envs/chematic-1.2.7 \
  --chematic-1.2.8-path $B/envs/chematic-1.2.8 --cosmolkit-path $B/envs/cosmolkit-0.6.4"
for corpus in chembl_accuracy_corpus_4999 nci_first_5k_smiles_only; do
  python3 scripts/benchmarks/bench_published_search_lane.py --corpus scripts/fixtures/$corpus.smi \
    --limit 3000 --blocks 5 --arms chematic-1.2.6,chematic-1.2.7,chematic-1.2.8,rdkit,cosmolkit \
    --rdkit-path $B/envs/rdkit-2026.9.2 $ARMS --output search-$corpus.json
done
PYTHONPATH=$B/envs/chematic-1.2.8 python3 scripts/benchmarks/bench_published_3d_lane.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --sample 300 --output 3d.json \
  --arms chematic-1.2.6,chematic-1.2.7,chematic-1.2.7-fallback,chematic-1.2.8,chematic-1.2.8-fallback,rdkit,cosmolkit \
  $ARMS --rdkit-path $B/envs/rdkit-2026.9.2
python3 scripts/benchmarks/bench_published_mcs.py --release-set v128 --uniform-smarts --blocks 40 \
  --wheel-dir $B/wheels --v126-path $B/envs/chematic-1.2.6 --v127-path $B/envs/chematic-1.2.7 \
  --v128-path $B/envs/chematic-1.2.8 --cosmolkit-path $B/envs/cosmolkit-0.6.4 --cosmolkit-version 0.6.4 --output mcs.json
```
