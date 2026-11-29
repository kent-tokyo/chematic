# Published Python package comparison, v1.2.7, 2026-11-29

This record measures the published chematic 1.2.7 wheel against the two
previous releases and two competitors, with the same inputs as the
[v1.2.6 record](2026-11-28-v126-published-comparison.md). It also adds a
search lane for the 1.2.7 search APIs. All five wheels came from PyPI and ran
on the same host in the same session:

| Arm | Wheel | SHA-256 |
|---|---|---|
| chematic 1.2.5 | `chematic-1.2.5-cp313-cp313-manylinux2014_x86_64…whl` | `8a2103052ff5db939d1b6adcd1addd46b57a7a34e2a784b8c2276b36aa32b66d` |
| chematic 1.2.6 | `chematic-1.2.6-cp313-cp313-manylinux2014_x86_64…whl` | `95a2746c143f8af87f80dd2e21d565d96cb5adce441ca1b7228d0dac73f821fd` |
| chematic 1.2.7 | `chematic-1.2.7-cp313-cp313-manylinux2014_x86_64…whl` | `36f7292065b8216e9e3e9b07cfd135ca9467b0af58f819b8b76e109fe18eaff5` |
| RDKit 2026.9.2 | `rdkit-2026.9.2-cp313-cp313-manylinux_2_28_x86_64.whl` | `d01598fffdcd48088661c57f97ba333d45ac5fd57ef69f649fd46eb5cb2453db` |
| COSMolKit 0.6.4 | `cosmolkit-0.6.4-cp313-cp313-manylinux_2_17_x86_64…whl` | `f9080e2a7a106e678472bd81cb2caf58d37592df7bdd049041643de069d95d30` |

**Host.** A shared Linux x86-64 cloud container (`Linux-6.18.44-fc-v880-x86_64-with-glibc2.39`, 4 vCPUs) running CPython 3.13.18. Each arm was installed into its own `--target` directory and ran in fresh processes. The lanes ran one after another, and the load average stayed between 0.0 and 2.5. RDKit 2026.09.3 was still not on PyPI; 2026.9.2 was the latest PyPI release. COSMolKit 0.6.4 was also the latest PyPI release.

**This host was slower than on 2026-11-28.** Every arm, RDKit included, took about 15–30% longer than in the v1.2.6 record. Absolute times therefore must not be compared across the two records. Compare arms within this record only.

Each lane reports failures, refusals, timeouts and unevaluable rows as counts. Timings are reported as a distribution, not only the median.

## Summary

- **Descriptors and fingerprints:** 1.2.5, 1.2.6 and 1.2.7 produce identical outputs. All three agree with RDKit on 1,000 of 1,000 rows for all 8 operations. Speed is not distinguishable between the three releases. The one exception is repeated QED, which is 0.03 ms per 1,000 molecules slower.
- **Search (new lane):** on 3,000 ChEMBL and 3,000 NCI rows, published 1.2.7 matches RDKit on every SMARTS, molecule-query and `SubstructLibrary` comparison. Delete, replace and side-chain edits differ only on one NCI perchlorate salt, and only because RDKit rewrites that input at parse time. `TautomerQuery` differs on 1 of 45,000 ChEMBL and 33 of 44,940 NCI comparisons, all from the oxime query `CC=NO`. No call was refused, failed or timed out. Medians are 1.5–3.6× faster than RDKit. COSMolKit 0.6.4 has SMARTS matching only, and chematic is 2.9–3.6× faster on it.
- **3D:** the common call returns the same outcomes as in 1.2.5 and 1.2.6, with 293 of 300 coordinate sets. The 1.2.7 fallback API, `etkdg_embed_multiple_confs_mixed_checked_with_fallback`, returns coordinates for **297 of 300**, the same as RDKit and COSMolKit, and satisfies declared stereo on **55 of 56** rows, also the same as RDKit and COSMolKit. Its median time is 22.3 ms; RDKit's is 44.4 ms.
- **MCS:** all five packages give RDKit-equivalent results on all 5 cases. The 1.2.7 timings are indistinguishable from 1.2.5 and 1.2.6.

## Descriptors and fingerprints

The script is [`bench_python_speed_frontier.py`](../scripts/benchmarks/bench_python_speed_frontier.py), with the same protocol as before: rows 0–999 of the pinned [RDKit.js corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) (SHA-256 `f48777e9…eee95f`), 8 operations, and 20 blocks of five fresh processes in rotating order. Here `--base-revision v1.2.6`, the older arm is 1.2.5, the baseline arm is 1.2.6 and the candidate arm is 1.2.7.

**Accuracy.** chematic 1.2.5, 1.2.6 and 1.2.7 agreed with RDKit on all 1,000 rows for all 8 operations, with 0 mismatches. The three releases produced identical outputs. COSMolKit also agreed with RDKit on all rows. The comparison is exact for fingerprints and within 1e-9 for floats. There were no parse failures or nonfinite values.

**Speed.** The values below are 20-block medians in milliseconds per 1,000 molecules, with the 10th–90th percentile in parentheses.

Parse plus operation:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.5 | 9.96 (8.72–13.9) | 9.88 (8.76–11.4) | 354.7 (326.6–393.9) | 10.8 (8.51–12.6) | 16.9 (15.3–20.3) | 40.8 (34.8–56.0) | 20.0 (17.7–21.5) | 432.3 (377.5–500.7) |
| chematic 1.2.6 | 9.81 (8.33–12.5) | 10.1 (8.20–12.9) | 335.0 (319.0–410.8) | 10.7 (8.90–14.0) | 17.0 (16.0–19.9) | 40.8 (37.8–50.7) | 20.4 (17.5–27.0) | 412.1 (381.9–496.8) |
| chematic 1.2.7 | 10.3 (9.66–13.4) | 10.2 (8.15–12.5) | 336.1 (322.1–404.8) | 10.2 (9.46–10.8) | 16.7 (15.3–19.3) | 40.6 (34.8–58.4) | 20.0 (18.3–27.3) | 409.7 (376.4–472.8) |
| RDKit 2026.9.2 | 163.9 (137.8–185.4) | 134.2 (118.5–185.9) | 1382.1 (1282.2–1574.4) | 153.4 (148.2–170.3) | 196.9 (185.2–229.8) | 198.6 (188.3–235.5) | 204.2 (172.6–241.9) | 888.1 (824.8–1093.5) |
| COSMolKit 0.6.4 | 125.2 (116.3–140.0) | 120.3 (105.8–136.9) | 1213.3 (1000.7–1391.2) | 125.0 (112.4–135.0) | 142.6 (121.6–177.2) | 150.1 (120.8–174.9) | 151.7 (125.3–181.0) | 1160.2 (1073.2–1285.7) |

First call on freshly parsed molecules:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.5 | 3.18 (2.93–4.29) | 3.11 (2.79–3.91) | 326.5 (273.0–413.1) | 4.26 (3.68–4.90) | 9.17 (7.96–10.9) | 31.6 (26.4–40.2) | 12.4 (10.7–14.8) | 409.9 (382.5–511.5) |
| chematic 1.2.6 | 3.14 (2.71–3.94) | 3.04 (2.61–3.74) | 341.5 (307.7–380.8) | 4.15 (3.61–4.88) | 9.04 (7.96–10.9) | 31.8 (29.8–39.8) | 12.5 (11.8–14.8) | 415.1 (349.9–471.5) |
| chematic 1.2.7 | 3.22 (2.94–4.15) | 3.23 (2.61–3.96) | 335.6 (281.6–384.5) | 4.13 (3.71–4.35) | 9.12 (8.22–10.3) | 32.2 (28.4–41.0) | 12.4 (10.7–15.2) | 403.0 (370.8–475.1) |
| RDKit 2026.9.2 | 6.81 (5.64–9.63) | 4.93 (4.72–6.56) | 1204.0 (1091.4–1265.2) | 0.49 (0.43–0.54) | 39.2 (37.9–42.4) | 39.1 (37.8–41.3) | 48.8 (41.9–56.0) | 711.7 (632.0–842.3) |
| COSMolKit 0.6.4 | 2.62 (2.49–2.84) | 1.94 (1.84–2.04) | 1091.0 (977.4–1187.0) | 0.50 (0.45–0.54) | 22.4 (18.9–24.5) | 23.5 (20.3–26.8) | 29.1 (24.3–40.7) | 975.5 (880.9–1167.5) |

Repeated call after one untimed call on each molecule:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.5 | 0.11 (0.09–0.16) | 0.12 (0.08–0.17) | 0.25 (0.22–0.29) | 0.06 (0.06–0.08) | 6.55 (5.62–8.34) | 6.69 (5.79–9.29) | 9.18 (8.64–9.77) | 374.8 (350.9–406.3) |
| chematic 1.2.6 | 0.11 (0.09–0.13) | 0.11 (0.09–0.17) | 0.23 (0.21–0.26) | 0.06 (0.06–0.09) | 6.42 (6.09–6.74) | 6.71 (6.35–7.70) | 9.40 (8.32–12.5) | 376.8 (343.3–417.4) |
| chematic 1.2.7 | 0.12 (0.10–0.16) | 0.12 (0.09–0.14) | 0.26 (0.23–0.31) | 0.06 (0.05–0.09) | 6.48 (5.91–7.17) | 6.74 (5.91–9.75) | 9.44 (9.10–10.6) | 369.6 (351.2–417.0) |
| RDKit 2026.9.2 | 0.81 (0.67–1.17) | 0.43 (0.36–0.62) | 1146.2 (1086.7–1378.8) | 0.13 (0.11–0.20) | 38.1 (33.8–47.6) | 39.2 (34.0–51.0) | 48.1 (40.2–54.0) | 714.8 (670.3–782.5) |
| COSMolKit 0.6.4 | 0.45 (0.38–0.51) | 0.47 (0.39–0.57) | 1058.5 (1000.0–1187.2) | 0.09 (0.07–0.15) | 22.0 (18.2–24.5) | 23.3 (18.6–30.5) | 27.8 (22.8–32.6) | 979.0 (906.1–1108.4) |

For every comparison of 1.2.7 with 1.2.5 or 1.2.6, the paired-ratio 95% interval in the JSON includes 1.0, with one exception. That exception is repeated QED: the 1.2.6/1.2.7 ratio is 0.86 (CI 0.82–0.95), so 1.2.7 was slightly slower. The absolute difference is 0.03 ms per 1,000 molecules.

Against RDKit, 1.2.7 was 2.2–15.7× faster in the parse-inclusive lanes, with every CI above 1. RDKit was faster in one lane: the first call to ring count, where RDKit ran at 0.12× chematic's time, because it perceives rings during parsing. Against COSMolKit, 1.2.7 was 2.8–12.5× faster in the parse-inclusive lanes. In the first-call lanes, COSMolKit was faster on four operations: TPSA (ratio 0.82), Labute ASA (0.59), chiral Morgan r2 (0.72) and ring count (0.12). The repeated-QED ratio against RDKit is about 4,500×. This reflects chematic's per-molecule cache, so it is not evidence of a faster QED algorithm.

Whole-process peak RSS, including imports and all 8 operations, was 89.4 MiB for each chematic release, 117.5 MiB for RDKit and 136.9 MiB for COSMolKit. Raw block samples, agreement checks and paired ratios are in [the descriptor JSON](2026-11-29-v127-published-speed.json).

## Search: SMARTS, molecule queries, edits, SubstructLibrary and TautomerQuery

The new script is [`bench_published_search_lane.py`](../scripts/benchmarks/bench_published_search_lane.py) (SHA-256 `4708d8a8…ae2083`). It uses the query sets of the source-build differential scripts, [`rdkit_substruct_edit_differential.py`](../scripts/validation/rdkit_substruct_edit_differential.py) and [`rdkit_substruct_library_differential.py`](../scripts/validation/rdkit_substruct_library_differential.py). It runs them on published wheels, in fresh processes, and records an outcome for every comparison. The inputs are the first 3,000 rows, after a seed-7 shuffle, of [`chembl_accuracy_corpus_4999.smi`](../scripts/fixtures/chembl_accuracy_corpus_4999.smi) (SHA-256 `1c47371d…`) and of [`nci_first_5k_smiles_only.smi`](../scripts/fixtures/nci_first_5k_smiles_only.smi) (SHA-256 `1d9fa413…`). Each corpus ran 5 blocks with rotating arm order. The first block also captured outputs for the accuracy comparison.

| Operation | Queries | chematic call (1.2.7) | RDKit call |
|---|---:|---|---|
| SMARTS match | 29 | `SmartsQuery(text).find_matches(mol)` | `GetSubstructMatches(MolFromSmarts(text))` |
| Molecule-query match | 29 | `mol_substruct_matches(mol, query, True, 100000)` | `GetSubstructMatches(MolFromSmiles(text))` |
| Delete | 6 | `delete_substructs` | `DeleteSubstructs` |
| Replace | 6 | `replace_substructs(…, replace_all=text == "Cl")` with `OS` | `ReplaceSubstructs(…, replaceAll=…)` |
| Side chains | 6 | `replace_sidechains` | `ReplaceSidechains` |
| Library build and search | 30 | `SubstructLibrary(mols).get_matches(query)` | `SubstructLibrary(MolHolder(), PatternHolder())`, `GetMatches(numThreads=1)` |
| Tautomer query | 15 | `TautomerQuery(query).substruct_matches(mol)` | `rdTautomerQuery.TautomerQuery(query).GetSubstructMatches(mol)` |

chematic molecules are parsed with `from_smiles(…).apply_aromaticity("rdkit_like")`, as in the differential scripts. Matches compare sets of matched atom sets. Edit products compare graph topology, with hydrogen counts and stereo flags ignored. The RDKit arm, rerun in its own worker process, is compared with the reference as a self-check, and it agreed on every comparison.

**API availability.** Only chematic 1.2.7 and RDKit have the molecule-query, edit, library and tautomer-query APIs. chematic 1.2.5, 1.2.6 and COSMolKit 0.6.4 are recorded as `unsupported` for those operations. COSMolKit has SMARTS matching (`QueryGraph.from_smarts`) and tautomer enumeration, but no molecule-as-query matching, edits, substructure library or tautomer query.

**Outcomes for published chematic 1.2.7 against RDKit 2026.9.2:**

| Operation | ChEMBL: agree / differ / refused·failed / unevaluable | NCI: agree / differ / refused·failed / unevaluable |
|---|---|---|
| SMARTS match | 87,000 / 0 / 0 / 0 | 86,884 / 0 / 0 / 116 |
| Molecule-query match | 87,000 / 0 / 0 / 0 | 86,884 / 0 / 0 / 116 |
| Delete | 18,000 / 0 / 0 / 0 | 17,970 / 6 / 0 / 24 |
| Replace | 17,997 + 3 order only / 0 / 0 / 0 | 17,969 + 1 order only / 6 / 0 / 24 |
| Side chains | 18,000 / 0 / 0 / 0 | 17,975 / 1 / 0 / 24 |
| SubstructLibrary (queries) | 30 / 0 / 0 / 0 over 3,000 rows | 30 / 0 / 0 / 0 over 2,996 rows |
| TautomerQuery | 44,999 / 1 / 0 / 0 | 44,907 / 33 / 0 / 60 |

- **Unevaluable** rows are inputs that RDKit 2026.9.2 does not parse: 4 of the 3,000 NCI rows, one of which chematic also refuses. The counts are those 4 rows times the number of queries.
- **All 13 NCI edit differences come from one row**, a perchlorate salt written as `OCl(=O)(=O)=O`. RDKit sanitization rewrites it as `[O-][Cl+3]([O-])([O-])O` before any edit runs, while chematic keeps the input bonds. The matched atoms agree, so this is an input-normalization difference, not an edit-logic difference.
- **Order only:** the replacement products are the same as RDKit's but in a different order. The source-build record also shows this.
- **All 34 TautomerQuery differences come from the oxime query `CC=NO`.** chematic's enumerator has no oxime/nitroso rule, so it misses targets such as nitroalkanes that RDKit's tautomers of `CC=NO` match. This is the residual already documented in [the substructure edits reference](../docs/reference/substructure-edits.md).
- On both corpora, chematic 1.2.5, 1.2.6 and COSMolKit 0.6.4 matched RDKit on every evaluable SMARTS comparison (87,000 and 86,884).

**Speed.** The values are 5-block medians in milliseconds for the whole corpus (all queries times all rows), with the 10th–90th percentile in parentheses. Parsing is timed separately and excluded from the operation times.

ChEMBL, 3,000 rows:

| Operation | chematic 1.2.5 | chematic 1.2.6 | chematic 1.2.7 | RDKit 2026.9.2 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|
| Parse | 58.4 (55.0–62.9) | 48.4 (44.9–75.0) | 53.2 (45.8–75.7) | 482.5 (435.9–496.9) | 464.7 (424.8–484.0) |
| SMARTS match | 276.9 (238.1–372.9) | 247.9 (191.1–368.0) | 231.3 (198.0–267.5) | 528.8 (447.0–781.3) | 834.5 (732.5–886.4) |
| Molecule-query match | — | — | 246.7 (187.5–250.1) | 559.6 (503.8–693.1) | — |
| Delete | — | — | 839.6 (739.2–950.8) | 2144.2 (1699.5–2236.1) | — |
| Replace | — | — | 1463.8 (1410.9–1888.3) | 4429.3 (3975.8–4775.7) | — |
| Side chains | — | — | 357.7 (346.4–461.0) | 526.3 (502.0–626.2) | — |
| Library build | — | — | 427.1 (396.5–451.7) | 857.7 (812.0–1142.7) | — |
| Library search, 30 queries | — | — | 57.4 (44.9–62.6) | 203.7 (191.0–323.5) | — |
| TautomerQuery match | — | — | 198.8 (154.8–247.3) | 356.4 (271.5–464.9) | — |

NCI, 3,000 rows:

| Operation | chematic 1.2.5 | chematic 1.2.6 | chematic 1.2.7 | RDKit 2026.9.2 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|
| Parse | 62.4 (47.6–72.2) | 54.2 (42.5–62.3) | 55.1 (52.2–77.7) | 189.2 (147.5–264.6) | 205.2 (174.0–262.3) |
| SMARTS match | 162.9 (134.8–194.8) | 148.7 (127.8–172.4) | 151.5 (136.1–248.5) | 421.0 (371.5–463.9) | 445.7 (373.5–550.5) |
| Molecule-query match | — | — | 182.3 (144.1–280.7) | 360.8 (294.8–579.1) | — |
| Delete | — | — | 352.9 (333.0–384.5) | 1185.6 (1061.6–1262.7) | — |
| Replace | — | — | 492.1 (490.4–634.3) | 1568.3 (1509.7–1805.3) | — |
| Side chains | — | — | 134.1 (117.3–176.5) | 248.5 (223.8–294.4) | — |
| Library build | — | — | 189.4 (186.1–284.1) | 418.3 (386.9–465.5) | — |
| Library search, 30 queries | — | — | 36.3 (33.1–55.6) | 101.9 (94.2–108.8) | — |
| TautomerQuery match | — | — | 89.5 (77.9–150.5) | 245.6 (189.8–274.2) | — |

By median ratio, RDKit took 1.5–3.6× as long as chematic 1.2.7 for each search operation on both corpora. COSMolKit took 2.9–3.6× as long for SMARTS matching. The three chematic releases are not distinguishable in SMARTS speed. `TautomerQuery` construction for the 15 queries took 1.7 ms in chematic and 38–44 ms in RDKit. The two toolkits do different work at construction, so this number is in the JSON but is not compared here. This lane has only 5 blocks and reports no paired confidence intervals, so treat ratios below about 1.3× as unconfirmed. Per-block timings, outcome counts and the first differing examples are in the [ChEMBL](2026-11-29-v127-published-search-chembl.json) and [NCI](2026-11-29-v127-published-search-nci.json) JSON files.

Stereo-aware search is outside this lane. chematic 1.2.7 does not support `useChirality=True` for molecule queries, and none of the queries declares stereo.

## MCS

The script is [`bench_published_mcs.py`](../scripts/benchmarks/bench_published_mcs.py), with the new `--release-set v127` and `--uniform-smarts`. It ran the same five cases as before in 40 rotating fresh-process blocks.

All five packages produced RDKit-equivalent queries that matched every input in all 5 cases and all 40 blocks. No result was limited by the timeout.

The table shows the median time of the second, repeated search on prepared molecules, in µs.

| Package | Benzene/toluene | Triangle/chain | Three-input | Bicyclic | Fused aromatic |
|---|---:|---:|---:|---:|---:|
| chematic 1.2.5 | 12.2 | 6.3 | 7.3 | 370.5 | 14.0 |
| chematic 1.2.6 | 12.0 | 6.4 | 6.8 | 392.9 | 15.3 |
| chematic 1.2.7 | 11.6 | 6.2 | 6.6 | 381.1 | 14.4 |
| RDKit 2026.9.2 | 64.3 | 27.6 | 29.9 | 363.8 | 83.8 |
| COSMolKit 0.6.4 | 52.2 | 25.7 | 26.4 | 451.8 | 67.9 |

The paired median ratios of RDKit to 1.2.7 are 4.9×, 4.1×, 4.2×, 0.88× (CI 0.85–1.01) and 5.9×. **On the bicyclic case, RDKit is about 12% faster**, as in the v1.2.6 record. COSMolKit to 1.2.7 is 3.9–4.4× on four cases and 1.08× (CI 0.97–1.31) on the bicyclic case. The 1.2.6/1.2.7 ratio interval includes 1 on four cases. On the bicyclic case it is 1.09 (CI 1.02–1.15), meaning 1.2.7 was slightly faster.

An earlier 20-block run in the same session showed 1.2.7 medians 20–30% higher, but every 1.2.7 interval in it included 1. The 40-block rerun did not reproduce that difference. Both runs are kept: [40 blocks](2026-11-29-v127-published-mcs-uniform.json) (used above) and [20 blocks](2026-11-29-v127-published-mcs-uniform-20block.json). The five cases are a small set.

## 3D: one conformer, ETKDG plus MMFF, with explicit outcomes

The script [`bench_published_3d_lane.py`](../scripts/benchmarks/bench_published_3d_lane.py) (SHA-256 `f88c83e2…edf2`) now takes `--arms`. It also has a `chematic-<v>-fallback` arm, which calls `etkdg_embed_multiple_confs_mixed_checked_with_fallback(1, random_seed=42, max_mmff_iters=200)` on the same install. The sample is the same as in the v1.2.6 record: 300 SMILES drawn with seed 20261128 from rows 1000–9999 of the RDKit.js corpus. The protocol, the deadline (10 s, including interpreter start), the RDKit scoring and the other calls are unchanged. Every arm passed the atom-order and connectivity check.

| Outcome (of 300) | 1.2.5 | 1.2.6 | 1.2.7 | 1.2.7 fallback API | RDKit 2026.9.2 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|---:|
| Coordinates returned | 293 | 293 | 293 | **297** | 297 | 297 |
| Refused with an error | 4 | 4 | 4 | 0 | 0 | 2 |
| Embedding failed | 2 | 2 | 2 | 2 | 2 | 0 |
| Deadline reached | 1 | 1 | 1 | 1 | 1 | 1 |
| MMFF converged (status 0) | 192 | 192 | 192 | 192 | 193 | 181 |
| MMFF not converged in 200 iterations | 101 | 101 | 101 | 101 | 99 | 111 |
| MMFF unavailable, unoptimized coordinates (−1) | 0 | 0 | 0 | 4 | 5 | 5 |
| Passed the geometry screen | 291 | 291 | 291 | 294 | 294 | 294 |
| Declared stereo satisfied (of 56) | 54 | 54 | 54 | **55** | 55 | 55 |
| Declared stereo violated | 0 | 0 | 0 | 0 | 0 | 0 |
| Declared stereo unevaluable (no coordinates) | 2 | 2 | 2 | 1 | 1 | 1 |

| Embedding + MMFF time, ms (returned rows) | p10 | Median | p90 | p99 | Max | Mean |
|---|---:|---:|---:|---:|---:|---:|
| chematic 1.2.5 | 8.1 | 22.8 | 101.9 | 1742 | 3912 | 86.6 |
| chematic 1.2.6 | 7.5 | 22.7 | 101.0 | 1741 | 3794 | 83.4 |
| chematic 1.2.7 | 8.1 | 22.1 | 95.8 | 1622 | 3947 | 81.9 |
| chematic 1.2.7 fallback API | 7.1 | 22.3 | 95.2 | 1716 | 3754 | 82.6 |
| RDKit 2026.9.2 | 23.7 | 44.4 | 128.5 | 1581 | 4121 | 111.1 |
| COSMolKit 0.6.4 | 23.8 | 42.5 | 136.2 | 1869 | 3521 | 108.3 |

The time excludes process start and adding hydrogens. Each percentile is over that arm's own returned rows (293 or 297).

- **The fallback API recovers all four MMFF-untyped rows** (7840, 1177, 9617 and 6287, which contain Co, B, Hg and Zn). For each one, it returns stereo-checked ETKDG coordinates with status −1 and the typing error as the reason, as RDKit and COSMolKit do. Row 1177 declares stereo, and the stereo is satisfied. Row 7840 fails the geometry screen in every arm that returns it, with 13 heavy-atom clashes and 3 angle flags. On the other 293 rows, the fallback arm's outcomes equal the common call's outcomes.
- The remaining losses are the same for chematic and RDKit: two embedding failures (a hexacoordinate Se and a large peptide) and one fullerene derivative that reached the deadline in every arm.
- The common call (`etkdg_embed_multiple_confs_mmff_corrected`) still refuses those four rows in 1.2.7. Callers who want RDKit's behaviour should use the fallback API.

This lane uses one seed and one conformer, and it scores no crystal or reference geometry. It shows whether each toolkit returns usable coordinates, how fast, and whether declared stereo survives. It does not measure conformer quality. Per-row outcomes are in [the 3D JSON](2026-11-29-v127-published-3d-lane.json).

## Reproduction

```sh
B=/path/to/workdir   # wheels in $B/wheels, one --target install per arm in $B/envs/<name>
python3 scripts/benchmarks/bench_python_speed_frontier.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --limit 1000 --blocks 20 --base-revision v1.2.6 \
  --older-wheel $B/wheels/chematic-1.2.5-*.whl --older-path $B/envs/chematic-1.2.5 \
  --baseline-wheel $B/wheels/chematic-1.2.6-*.whl --baseline-path $B/envs/chematic-1.2.6 \
  --candidate-wheel $B/wheels/chematic-1.2.7-*.whl --candidate-path $B/envs/chematic-1.2.7 \
  --rdkit-path $B/envs/rdkit-2026.9.2 --cosmolkit-path $B/envs/cosmolkit-0.6.4 --output speed.json
# RDKit installed in the interpreter that runs the remaining commands
ARMS="--chematic-1.2.5-path $B/envs/chematic-1.2.5 --chematic-1.2.6-path $B/envs/chematic-1.2.6 \
  --chematic-1.2.7-path $B/envs/chematic-1.2.7 --cosmolkit-path $B/envs/cosmolkit-0.6.4"
for corpus in chembl_accuracy_corpus_4999 nci_first_5k_smiles_only; do
  python3 scripts/benchmarks/bench_published_search_lane.py --corpus scripts/fixtures/$corpus.smi \
    --limit 3000 --blocks 5 --rdkit-path $B/envs/rdkit-2026.9.2 $ARMS --output search-$corpus.json
done
PYTHONPATH=$B/envs/chematic-1.2.7 python3 scripts/benchmarks/bench_published_3d_lane.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --sample 300 --output 3d.json \
  --arms chematic-1.2.5,chematic-1.2.6,chematic-1.2.7,chematic-1.2.7-fallback,rdkit,cosmolkit $ARMS
python3 scripts/benchmarks/bench_published_mcs.py --release-set v127 --uniform-smarts --blocks 40 \
  --wheel-dir $B/wheels --v125-path $B/envs/chematic-1.2.5 --v126-path $B/envs/chematic-1.2.6 \
  --v127-path $B/envs/chematic-1.2.7 --cosmolkit-path $B/envs/cosmolkit-0.6.4 --cosmolkit-version 0.6.4 --output mcs.json
```
