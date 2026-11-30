# Published Python package comparison, v1.2.10, 2026-11-30

This record compares the published chematic 1.2.10 wheel with 1.2.9, 1.2.8,
RDKit 2026.9.3 and COSMolKit 0.6.4. It covers three lanes:

- **Search**, as in the [v1.2.8 record](2026-11-29-v128-published-comparison.md). The `useChirality=True` lane now also reports the first stereo query and the later queries separately.
- **SMARTS sets**, a new lane. It matches 946 SMARTS shipped inside the RDKit wheel against 3,000 molecules, and it compares `SmartsSet` with per-pair matching.
- **3D**, one conformer with ETKDG plus MMFF, unchanged from the v1.2.8 record.

The descriptor and MCS lanes were not re-run; their latest published-wheel results are in the v1.2.8 record.

All five wheels came from PyPI and ran on the same host in the same session:

| Arm | Wheel | SHA-256 |
|---|---|---|
| chematic 1.2.8 | `chematic-1.2.8-cp313-cp313-manylinux2014_x86_64…whl` | `83d89412d5d7547a2831f485a9ed1329487ccc1645d1dbd21c676ac03ca1212b` |
| chematic 1.2.9 | `chematic-1.2.9-cp313-cp313-manylinux2014_x86_64…whl` | `92d763c882339cacd3d387ba0f9e64d23852b25c33f10eea8a0277d78e591d7e` |
| chematic 1.2.10 | `chematic-1.2.10-cp313-cp313-manylinux2014_x86_64…whl` | `324ea76e43c3e070f0cd4762c98c62df057c1f30e86251e0027979b732e6fdfa` |
| RDKit 2026.9.3 | `rdkit-2026.9.3-cp313-cp313-manylinux_2_28_x86_64.whl` | `12543fa43e5aba0188e6bce9275cc9230cc93894fc161de6c50f5d7f31260a8d` |
| COSMolKit 0.6.4 | `cosmolkit-0.6.4-cp313-cp313-manylinux_2_17_x86_64…whl` | `f9080e2a7a106e678472bd81cb2caf58d37592df7bdd049041643de069d95d30` |

**Host.** The host was a shared Linux x86-64 cloud container (`Linux-6.18.44-fc-v880-x86_64-with-glibc2.39`, 4 vCPUs) running CPython 3.13.18.

- Each arm was installed into its own `--target` directory and ran in fresh processes.
- The lanes ran one after another. The load average stayed between 0.3 and 1.9.
- RDKit 2026.9.3 is the latest release on PyPI and the version used by the external score table. Earlier records used 2026.9.2.
- This host was slower and noisier than the one in the v1.2.8 record. RDKit's ChEMBL parse, for example, took 590 ms here and 372 ms there. **Compare arms within this record only.**

## Summary

- **`useChirality=True` search is no longer slower than RDKit.** Over 20 queries on 3,000 molecules, published 1.2.10 took 480 ms on ChEMBL and 244 ms on NCI. RDKit took 572 ms and 346 ms. Published 1.2.9 took 5,942 ms and 2,931 ms, so 1.2.10 is about 12× faster than 1.2.9 on this lane. Results agree with RDKit on all 60,000 ChEMBL and 59,920 NCI comparisons.
  - The first stereo query on each molecule pays for stereo perception. On ChEMBL that query took 54 ms in chematic and 25 ms in RDKit, and its per-call p95 was 115 µs against 17 µs. The later 19 queries reuse the perception and are faster than RDKit.
- **`SmartsSet`**: 946 SMARTS against 3,000 molecules took 1.05 s with one thread. Per-pair `SmartsQuery.matches` in the same wheel took 4.83 s, and RDKit's `HasSubstructMatch` loop took 17.3 s. All six arms returned the same 22,415 matching pairs as RDKit, with the same digest.
- **Other search operations:** every chematic release matches RDKit on every SMARTS, molecule-query and `SubstructLibrary` comparison. `TautomerQuery` now agrees on all evaluable comparisons in both corpora; 1.2.8 differed on 1 ChEMBL and 6 NCI comparisons. Edit differences are the same perchlorate row as in earlier records.
- **3D:** chematic 1.2.8, 1.2.9 and 1.2.10 all return coordinates for 297 of 300 rows, the same as RDKit 2026.9.3 and COSMolKit. Declared stereo is satisfied on 55 of 56 rows in every arm. chematic's median time is 29 ms against RDKit's 53 ms, but its p99 is higher: 2,255 ms against 896 ms.
- **Possible regression to check:** per-pair `SmartsQuery.matches` took 4.83 s in 1.2.10 and 4.21 s in 1.2.9 on the SMARTS-set lane, and the p10–p90 ranges do not overlap. The search lane's `find_matches` timings do not show a consistent difference. This needs a dedicated run before it is called a regression.

## Search: SMARTS, molecule queries, chirality, edits, SubstructLibrary and TautomerQuery

The script is [`bench_published_search_lane.py`](../scripts/benchmarks/bench_published_search_lane.py) (SHA-256 `6ba821ed…dc564f`). Changes since the v1.2.8 record:

- two new arm names, `chematic-1.2.9` and `chematic-1.2.10`;
- `mol_match` and `mol_match_chiral` also record the first query's time, the later queries' time, and per-call p50/p95 for each.

In the chirality lane the first query, `C[C@H](N)C=O`, is the first `use_chirality=True` call on each molecule. 1.2.10 perceives stereo lazily and keeps it on the molecule ([#1411](https://github.com/kent-tokyo/chematic/pull/1411), [#1415](https://github.com/kent-tokyo/chematic/pull/1415)), so that query includes the perception and the later 19 can reuse it. Earlier operations in the same worker do not compute it.

The queries, inputs and comparison rules are otherwise unchanged. The inputs are the first 3,000 rows, after a seed-7 shuffle, of [`chembl_accuracy_corpus_4999.smi`](../scripts/fixtures/chembl_accuracy_corpus_4999.smi) and of [`nci_first_5k_smiles_only.smi`](../scripts/fixtures/nci_first_5k_smiles_only.smi). Each corpus ran 5 blocks in rotating arm order.

**Outcomes for published chematic 1.2.10 against RDKit 2026.9.3:**

| Operation | ChEMBL: agree / differ / refused·failed / unevaluable | NCI: agree / differ / refused·failed / unevaluable |
|---|---|---|
| SMARTS match | 87,000 / 0 / 0 / 0 | 86,884 / 0 / 0 / 116 |
| Molecule-query match | 87,000 / 0 / 0 / 0 | 86,884 / 0 / 0 / 116 |
| **Molecule-query match, `useChirality=True`** | **60,000 / 0 / 0 / 0** | **59,920 / 0 / 0 / 80** |
| Delete | 18,000 / 0 / 0 / 0 | 17,970 / 6 / 0 / 24 |
| Replace | 17,997 + 3 order only / 0 / 0 / 0 | 17,969 + 1 order only / 6 / 0 / 24 |
| Side chains | 18,000 / 0 / 0 / 0 | 17,975 / 1 / 0 / 24 |
| SubstructLibrary (queries) | 30 / 0 / 0 / 0 over 3,000 rows | 30 / 0 / 0 / 0 over 2,996 rows |
| **TautomerQuery** | **45,000 / 0 / 0 / 0** | **44,940 / 0 / 0 / 60** |

- **Unevaluable** rows are the 4 NCI inputs that RDKit 2026.9.3 does not parse, times the number of queries. chematic refuses one of those 4.
- **Edits:** all 13 NCI differences come from one perchlorate salt, `…OCl(=O)(=O)=O`, which RDKit rewrites at parse time. They are the same as in the 1.2.7 and 1.2.8 records.
- **TautomerQuery:** 1.2.9 and 1.2.10 agree on every evaluable comparison. 1.2.8 differed on 1 ChEMBL and 6 NCI nitroalkene targets of `CC=NO`; [#1385](https://github.com/kent-tokyo/chematic/pull/1385) fixed that.
- 1.2.8 and 1.2.9 have the same outcomes as 1.2.10 except for that `TautomerQuery` row. COSMolKit 0.6.4 supports only the SMARTS operation and agrees on every evaluable comparison.

**Speed.** The values are 5-block medians in milliseconds for the whole corpus (all queries times all rows), with the 10th–90th percentile in parentheses. Parsing is timed separately.

ChEMBL, 3,000 rows:

| Operation | chematic 1.2.8 | chematic 1.2.9 | chematic 1.2.10 | RDKit 2026.9.3 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|
| Parse | 70.1 (64.7–80.8) | 83.6 (67.0–94.9) | 85.6 (68.5–95.5) | 589.7 (545.8–995.7) | 580.8 (538.0–613.9) |
| SMARTS match | 361.7 (315.7–398.7) | 399.9 (339.0–522.4) | 370.6 (344.4–479.6) | 706.1 (646.5–920.8) | 868.4 (849.4–1104.8) |
| Molecule-query match | 406.6 (331.0–485.6) | 406.6 (360.5–508.8) | 422.9 (348.3–455.8) | 749.4 (671.0–845.3) | — |
| **`useChirality=True` match, 20 queries** | 6043.8 (5450.6–6295.6) | 5942.1 (5302.4–6648.1) | **480.1 (440.2–517.7)** | **572.3 (478.9–619.4)** | — |
| first stereo query | 304.5 (292.2–347.6) | 315.0 (261.4–445.1) | 53.8 (50.2–74.0) | 24.7 (22.7–36.7) | — |
| later 19 queries | 5739.3 (5150.8–5950.9) | 5624.2 (5041.1–6203.0) | 426.8 (390.0–443.7) | 535.6 (455.3–594.7) | — |
| Delete | 1136.0 (1046.0–1406.3) | 1103.0 (985.2–1277.6) | 1109.6 (1070.8–1255.9) | 3032.7 (2575.7–3270.3) | — |
| Replace | 1935.4 (1772.0–2280.2) | 1943.4 (1658.1–2302.6) | 1941.3 (1748.5–2144.6) | 6448.7 (5965.1–6924.8) | — |
| Side chains | 465.6 (415.6–804.1) | 450.2 (412.4–633.1) | 496.4 (449.9–584.1) | 705.3 (627.7–784.4) | — |
| Library build | 618.0 (544.1–869.8) | 562.2 (536.8–574.0) | 546.8 (526.8–617.5) | 1142.8 (1106.9–1296.0) | — |
| Library search, 30 queries | 86.3 (68.2–112.6) | 81.2 (71.9–86.5) | 89.4 (73.5–124.1) | 271.9 (239.3–282.2) | — |
| TautomerQuery match | 336.6 (265.1–418.3) | 283.1 (259.8–346.7) | 273.5 (261.8–401.3) | 420.5 (369.3–490.0) | — |

NCI, 3,000 rows:

| Operation | chematic 1.2.8 | chematic 1.2.9 | chematic 1.2.10 | RDKit 2026.9.3 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|
| Parse | 72.0 (62.9–73.6) | 65.3 (62.1–89.8) | 73.5 (61.9–118.6) | 237.4 (222.2–248.0) | 292.2 (260.2–383.0) |
| SMARTS match | 233.0 (199.5–259.4) | 224.2 (192.9–232.2) | 252.0 (212.7–360.8) | 490.5 (479.0–534.0) | 625.1 (545.5–834.7) |
| Molecule-query match | 266.4 (235.6–374.5) | 270.6 (239.5–366.4) | 295.0 (254.4–374.6) | 484.7 (463.3–541.4) | — |
| **`useChirality=True` match, 20 queries** | 3019.1 (2857.9–3858.0) | 2930.9 (2642.4–3374.6) | **243.8 (230.3–334.7)** | **346.0 (317.7–488.4)** | — |
| first stereo query | 136.9 (131.8–204.6) | 136.4 (129.7–203.8) | 9.40 (8.59–13.1) | 15.2 (15.1–18.3) | — |
| later 19 queries | 2829.3 (2721.0–3658.0) | 2801.2 (2509.5–3170.8) | 235.2 (220.9–321.5) | 330.9 (302.5–470.0) | — |
| Delete | 516.8 (474.9–727.9) | 545.0 (456.5–559.9) | 499.7 (479.9–601.9) | 1591.7 (1423.8–1960.9) | — |
| Replace | 635.4 (581.7–687.9) | 725.6 (590.4–897.5) | 711.0 (638.7–924.2) | 2120.3 (1962.0–2422.7) | — |
| Side chains | 152.9 (151.3–196.3) | 147.0 (139.9–185.3) | 176.4 (145.3–216.2) | 319.3 (298.1–457.1) | — |
| Library build | 267.2 (263.0–341.8) | 264.4 (232.9–311.4) | 291.2 (236.8–369.6) | 505.6 (484.1–635.7) | — |
| Library search, 30 queries | 57.7 (40.5–70.2) | 42.3 (39.5–46.4) | 58.7 (41.3–74.9) | 132.2 (115.9–136.0) | — |
| TautomerQuery match | 143.3 (127.6–198.0) | 134.9 (125.6–172.8) | 145.3 (133.3–163.0) | 251.2 (227.3–275.6) | — |

Per-call latency of `useChirality=True` matching, in µs. Each value is the median over the 5 blocks of that block's per-call p50 or p95:

| Corpus | Calls | chematic 1.2.9 p50 / p95 | chematic 1.2.10 p50 / p95 | RDKit 2026.9.3 p50 / p95 |
|---|---|---:|---:|---:|
| ChEMBL | first stereo query | 88.8 / 205.4 | 5.0 / **114.7** | 6.5 / 16.7 |
| ChEMBL | later 19 queries | 87.2 / 208.6 | 5.4 / 14.3 | 7.1 / 20.7 |
| NCI | first stereo query | 38.8 / 92.1 | 2.3 / 6.0 | 4.5 / 8.1 |
| NCI | later 19 queries | 42.8 / 104.6 | 3.4 / 8.5 | 4.7 / 11.1 |

- **The whole chirality lane is now 1.2–1.4× faster in 1.2.10 than in RDKit**, by median. In 1.2.8 it was 7–8× slower than RDKit 2026.9.2.
- **The first stereo query on ChEMBL is still about 2× slower than RDKit.** Its p95 is 115 µs against 17 µs, because stereo perception is paid on that call. On NCI, whose molecules are smaller, the first query is faster than RDKit.
- The other operations are within noise across the three chematic releases on this host. RDKit took 1.4–3.3× as long as chematic 1.2.10 for each of them, by median.

Raw blocks and per-comparison outcomes: [ChEMBL JSON](2026-11-30-v1210-published-search-chembl.json), [NCI JSON](2026-11-30-v1210-published-search-nci.json).

## SMARTS sets: 946 patterns against 3,000 molecules

The new script is [`bench_published_smarts_set.py`](../scripts/benchmarks/bench_published_smarts_set.py) (the run used SHA-256 `a3693343…07880f8`; the committed file differs only by lint fixes: import order and an explicit `check=False`). The pattern set comes from data files inside the RDKit 2026.9.3 wheel, so it is pinned by that wheel:

- `Data/Pains/wehi_pains.csv`: 480 PAINS SMARTS;
- `Data/FunctionalGroups.txt`: 38 functional-group SMARTS;
- `Data/SmartsLib/RLewis_smarts.txt`: 428 SMARTS.

RDKit parsed all 946 (pattern-list SHA-256 `f9d8d3fb…d42180`). The molecules are the first 3,000 rows of the pinned [RDKit.js corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) (SHA-256 `f48777e9…eee95f`), so the lane covers 2,838,000 pairs.

The arms, each in a fresh process, 5 blocks in rotating order:

- `chematic-1.2.10-set`: `chematic.SmartsSet(patterns)`, then `get_matches_many(mols, n_threads=1)` twice. The second call reuses the same parsed molecules.
- `chematic-<v>-pair`: `SmartsQuery(p)` compiled once per pattern, then `query.matches(mol)` for every pair.
- `rdkit`: `MolFromSmarts` once per pattern, then `mol.HasSubstructMatch(query)` for every pair.
- `cosmolkit`: `QueryGraph.from_smarts` once per pattern, then `mol.has_substruct_match(query)` for every pair.

**Accuracy.** Every arm parsed all 3,000 molecules and all 946 patterns. Every arm returned the same 22,415 matching (molecule, pattern) pairs as RDKit, with 0 missing and 0 extra, and the same pair digest (`de04d8f3…`) in every block.

**Speed.** The values are 5-block medians in milliseconds, with the 10th–90th percentile in parentheses. Matching runs on one thread in every arm.

| Arm | Compile 946 patterns | Parse 3,000 molecules | Match all pairs | Repeated match |
|---|---:|---:|---:|---:|
| **chematic 1.2.10 `SmartsSet`** | 10.4 (9.6–14.5) | 36.5 (28.1–45.6) | **1045 (999–1211)** | 991 (896–1219) |
| chematic 1.2.10 per pair | 5.8 (5.0–7.6) | 33.1 (31.2–36.1) | 4831 (4613–5489) | — |
| chematic 1.2.9 per pair | 5.7 (5.5–7.3) | 32.4 (30.5–40.1) | 4215 (4029–4414) | — |
| chematic 1.2.8 per pair | 6.7 (5.6–8.9) | 44.0 (30.1–51.5) | 4479 (4313–5244) | — |
| RDKit 2026.9.3 per pair | 34.7 (28.3–50.3) | 606.0 (489.9–652.6) | 17258 (14402–17483) | — |
| COSMolKit 0.6.4 per pair | 40.6 (36.7–71.1) | 536.3 (520.0–678.7) | 19556 (17920–23353) | — |

- **`SmartsSet` took 1.05 s, 4.6× less than per-pair matching in the same wheel and 16.5× less than RDKit's per-pair loop.** Compiling the set took 10 ms.
- The repeated call is about as fast as the first, so most of the time is matching, not per-molecule setup.
- The speed-up is smaller than the 136× in the [reaction-template record](2026-11-30-smarts-set.md). There, the exact screens remove 99.6% of 50 million pairs. Alerts and functional groups share more common atoms and bonds, so the screens remove fewer pairs here.
- **Per-pair `SmartsQuery.matches` was 15% slower in 1.2.10 than in 1.2.9 in this lane** (4.83 s against 4.21 s; the p10–p90 ranges do not overlap). The search lane's per-pair SMARTS timings do not show the same difference consistently. A separate run on this question is needed before calling it a regression.

Raw blocks: [SMARTS-set JSON](2026-11-30-v1210-published-smarts-set.json).

## 3D: one conformer, ETKDG plus MMFF, with explicit outcomes

The script [`bench_published_3d_lane.py`](../scripts/benchmarks/bench_published_3d_lane.py) (SHA-256 `b0294f5c…b7e4`) has three new arm names, `chematic-1.2.9`, `chematic-1.2.10` and `chematic-1.2.10-fallback`. The sample, deadline, calls and scoring are the same as in the v1.2.8 record: 300 SMILES drawn with seed 20261128 from rows 1000–9999 of the RDKit.js corpus, a 10 s deadline including interpreter start, one seed and one conformer. Every arm passed the atom-order and connectivity check.

| Outcome (of 300) | 1.2.8 | 1.2.9 | **1.2.10 default** | 1.2.10 fallback API | RDKit 2026.9.3 | COSMolKit 0.6.4 |
|---|---:|---:|---:|---:|---:|---:|
| Coordinates returned | 297 | 297 | **297** | 297 | 297 | 297 |
| Refused with an error | 0 | 0 | 0 | 0 | 0 | 2 |
| Embedding failed | 2 | 2 | 2 | 2 | 2 | 0 |
| Deadline reached | 1 | 1 | 1 | 1 | 1 | 1 |
| MMFF converged (status 0) | 192 | 192 | 192 | 192 | 193 | 181 |
| Passed the geometry screen | 294 | 294 | 294 | 294 | 294 | 294 |
| Declared stereo satisfied (of 56) | 55 | 55 | 55 | 55 | 55 | 55 |
| Declared stereo violated | 0 | 0 | 0 | 0 | 0 | 0 |

| Embedding + MMFF time, ms (returned rows) | p10 | Median | p90 | p99 | Max | Mean |
|---|---:|---:|---:|---:|---:|---:|
| chematic 1.2.8 | 9.0 | 28.8 | 133.3 | 1984 | 4992 | 107.9 |
| chematic 1.2.9 | 9.3 | 29.0 | 131.0 | 2069 | 5539 | 109.9 |
| chematic 1.2.10 default | 8.8 | 29.5 | 130.9 | 2255 | 5131 | 110.1 |
| chematic 1.2.10 fallback API | 9.0 | 29.2 | 124.5 | 2078 | 5048 | 108.8 |
| RDKit 2026.9.3 | 27.4 | 52.5 | 138.6 | 896 | 2878 | 99.7 |
| COSMolKit 0.6.4 | 29.4 | 54.8 | 158.0 | 2106 | 5225 | 141.2 |

- 1.2.8, 1.2.9 and 1.2.10 have the same outcomes. The 1.2.10 additions (coordinate maps, restraints, RMS pruning) are separate calls that this lane does not use.
- **chematic is faster at the median and p10, but slower in the tail.** RDKit 2026.9.3's p99 is 896 ms against chematic's 2,255 ms, and RDKit's mean is about 10% lower. In the v1.2.8 record, RDKit 2026.9.2's p99 was 1,364 ms and chematic's 1,335 ms on a faster host. The few slow rows decide the tail, so this needs a per-row check before drawing a conclusion.

This lane uses one seed and one conformer, and it scores no crystal or reference geometry. It does not measure conformer quality. Per-row outcomes are in [the 3D JSON](2026-11-30-v1210-published-3d-lane.json).

## Reproduction

```sh
B=/path/to/workdir   # wheels in $B/wheels, one --target install per arm in $B/envs/<name>
# RDKit 2026.9.3 installed in the interpreter that runs these commands
ARMS="--chematic-1.2.8-path $B/envs/chematic-1.2.8 --chematic-1.2.9-path $B/envs/chematic-1.2.9 \
  --chematic-1.2.10-path $B/envs/chematic-1.2.10 --cosmolkit-path $B/envs/cosmolkit-0.6.4"
for corpus in chembl_accuracy_corpus_4999 nci_first_5k_smiles_only; do
  python3 scripts/benchmarks/bench_published_search_lane.py --corpus scripts/fixtures/$corpus.smi \
    --limit 3000 --blocks 5 --arms chematic-1.2.8,chematic-1.2.9,chematic-1.2.10,rdkit,cosmolkit \
    --rdkit-path $B/envs/rdkit-2026.9.3 $ARMS --output search-$corpus.json
done
E=$B/envs
python3 scripts/benchmarks/bench_published_smarts_set.py --rdkit-data $E/rdkit-2026.9.3/rdkit/Data \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --limit 3000 --blocks 5 \
  --arm chematic-1.2.10-set=$E/chematic-1.2.10 --arm chematic-1.2.10-pair=$E/chematic-1.2.10 \
  --arm chematic-1.2.9-pair=$E/chematic-1.2.9 --arm chematic-1.2.8-pair=$E/chematic-1.2.8 \
  --arm rdkit=$E/rdkit-2026.9.3 --arm cosmolkit=$E/cosmolkit-0.6.4 --output smarts-set.json
PYTHONPATH=$E/chematic-1.2.10 python3 scripts/benchmarks/bench_published_3d_lane.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi --sample 300 --output 3d.json \
  --arms chematic-1.2.8,chematic-1.2.9,chematic-1.2.10,chematic-1.2.10-fallback,rdkit,cosmolkit \
  $ARMS --rdkit-path $E/rdkit-2026.9.3
```
