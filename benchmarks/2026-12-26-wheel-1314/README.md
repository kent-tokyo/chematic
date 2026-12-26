# Published chematic 1.3.14 and RDKit 2026.9.3, 2026-12-26

The PyPI wheels of chematic **1.3.14**, 1.3.12 and 1.2.13 and of RDKit
2026.9.3, measured on GitHub-hosted Linux runners. It replaces the 1.3.12
comparison of 2026-12-23, which remains in the `v1.3.14` tag.

## Summary

- **Same answers as RDKit.** One million ChEMBL molecules gave the same
  results in all three workloads, including 100 million SMARTS decisions. In
  the other lanes the only differences are 13 edit comparisons on NCI, known
  since v1.2.13.
- **Faster than RDKit in every timed workload but one.** The exception is the
  first ring count on a parsed molecule, because RDKit finds rings while parsing.
- **Slower than 1.3.12 in some places.** Replacing substructures takes 9% longer
  on ChEMBL (20% longer than 1.2.13) and 9% longer on NCI. QED takes 2-3%
  longer and `SmartsSet` matching 3% longer.
- **MCS is faster than in 1.3.12** on the bicyclic and benzene/toluene cases.
  Benzene/toluene, triangle/chain and three-input are still slower than in 1.2.13.

## One million molecules

Median of three runs per engine, one thread, including SMILES parsing.

| One million ChEMBL 36 SMILES | chematic 1.3.14 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 17.20 s | 515.98 s | 30.0× |
| Morgan fingerprint (radius 2, 2,048 bits) | 10.26 s | 102.21 s | 10.0× |
| TPSA | 6.14 s | 78.98 s | 12.9× |

The slowest and fastest run of each engine differ by at most 4.1%.
Both engines processed all 1,000,000 rows. SMARTS decisions, Morgan bits and
atom counts are identical on every row, and TPSA agrees within 1e-9.

Both engines compiled the patterns beforehand. chematic makes one
`SmartsSet.get_matches` call per molecule and RDKit makes 100
`HasSubstructMatch` calls, so the SMARTS row includes that difference in Python
calls. Process start, file reading and output comparison are not timed.

This run used a different host from the 1.3.12 record, so the seconds in the two
records cannot be compared.

## Descriptors and fingerprints

Rows 0–999 of the [RDKit.js corpus](../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi),
20 blocks of fresh processes in rotating order. All arms agree with RDKit on
all 1,000 rows for all 8 operations: exactly for fingerprints and ring counts,
within 1e-9 for the others. Values are medians in ms per 1,000 molecules, with the
10th–90th percentile.

Parsing plus the operation:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.13 | 7.55 (7.49–7.60) | 7.73 (7.68–7.90) | 179 (178–179) | 8.47 (8.42–8.56) | 14.6 (14.5–14.8) | 34.5 (34.2–35.0) | 17.9 (17.8–18.0) | 168 (168–169) |
| chematic 1.3.12 | 6.07 (5.99–6.12) | 6.20 (6.14–6.32) | 167 (167–168) | 6.94 (6.88–7.04) | 12.6 (12.5–12.8) | 31.6 (31.4–31.9) | 15.7 (15.6–15.9) | 161 (161–162) |
| chematic 1.3.14 | 6.06 (6.00–6.10) | 6.22 (6.18–6.27) | 171 (171–172) | 6.95 (6.92–7.01) | 12.6 (12.5–12.8) | 31.9 (31.6–32.2) | 15.8 (15.7–15.9) | 163 (162–163) |
| RDKit 2026.9.3 | 129 (129–130) | 127 (127–127) | 1089 (1083–1096) | 125 (125–126) | 160 (159–161) | 161 (161–162) | 172 (171–172) | 890 (886–896) |

First call on freshly parsed molecules, parsing excluded:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.13 | 2.77 (2.74–2.92) | 2.79 (2.72–2.92) | 171 (170–172) | 3.85 (3.83–3.91) | 9.15 (9.06–9.20) | 28.5 (28.4–28.9) | 12.4 (12.3–12.6) | 161 (161–162) |
| chematic 1.3.12 | 2.81 (2.75–2.93) | 2.77 (2.72–2.83) | 163 (163–164) | 3.81 (3.77–3.85) | 8.68 (8.63–8.78) | 27.5 (27.3–27.8) | 12.0 (11.8–12.0) | 157 (156–157) |
| chematic 1.3.14 | 2.77 (2.73–2.82) | 2.74 (2.71–2.79) | 167 (166–169) | 3.83 (3.77–4.06) | 8.65 (8.57–8.73) | 27.7 (27.4–28.5) | 11.9 (11.8–12.0) | 158 (158–159) |
| RDKit 2026.9.3 | 5.51 (5.44–5.63) | 3.83 (3.76–3.88) | 925 (921–936) | 0.44 (0.42–0.45) | 35.1 (34.9–35.3) | 35.5 (35.4–35.7) | 44.6 (44.4–44.8) | 731 (729–734) |

Repeated-call timings are in [speed.json](speed.json).

## Substructure search

The first 3,000 rows of the ChEMBL and NCI fixtures after a seed-7 shuffle, 5 blocks.
Outcomes for 1.3.14 against RDKit; 1.3.12 and 1.2.13 have the same ones.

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

chematic refused or failed no comparison. The unevaluable NCI comparisons come from the 4
inputs that RDKit does not parse. The 13 differences are in delete,
replace and side chains; the v1.2.13 record traced them to one perchlorate salt
that RDKit rewrites while parsing.

Median ms for all queries over all rows, with the 10th–90th percentile.

ChEMBL:

| Operation | chematic 1.2.13 | chematic 1.3.12 | chematic 1.3.14 | RDKit 2026.9.3 |
|---|---:|---:|---:|---:|
| Parse | 45.9 (45.4–46.2) | 38.2 (37.9–38.6) | 38.6 (38.4–38.7) | 388 (386–389) |
| SMARTS match | 235 (231–243) | 227 (226–229) | 229 (224–242) | 511 (504–523) |
| Molecule-query match | 232 (230–246) | 210 (209–220) | 207 (203–218) | 508 (502–527) |
| `useChirality=True` match, 20 queries | 278 (276–292) | 242 (236–244) | 243 (235–250) | 388 (374–397) |
| Delete | 388 (386–390) | 398 (396–401) | 407 (407–408) | 2,018 (2,011–2,022) |
| Replace | 587 (586–590) | 647 (645–648) | 705 (705–708) | 4,114 (4,110–4,144) |
| Side chains | 85.5 (81.2–140) | 90.4 (89.2–143) | 92.8 (90.6–139) | 455 (449–502) |
| Library build | 247 (247–248) | 244 (244–245) | 243 (243–246) | 851 (851–854) |
| Library search, 30 queries | 45.0 (44.6–45.4) | 40.3 (39.9–40.9) | 39.8 (39.2–41.3) | 178 (175–179) |
| TautomerQuery build | 8.00 (7.93–8.06) | 2.85 (2.76–2.91) | 2.67 (2.55–2.77) | 34.2 (33.6–34.5) |
| TautomerQuery match | 507 (505–508) | 166 (165–168) | 164 (162–170) | 288 (279–292) |

NCI:

| Operation | chematic 1.2.13 | chematic 1.3.12 | chematic 1.3.14 | RDKit 2026.9.3 |
|---|---:|---:|---:|---:|
| Parse | 41.4 (41.0–42.3) | 31.4 (31.2–31.6) | 32.0 (31.4–32.5) | 181 (180–182) |
| SMARTS match | 148 (145–149) | 142 (141–144) | 142 (140–145) | 362 (336–393) |
| Molecule-query match | 154 (149–181) | 142 (132–144) | 138 (136–144) | 360 (336–370) |
| `useChirality=True` match, 20 queries | 141 (139–142) | 108 (106–112) | 104 (103–111) | 245 (226–265) |
| Delete | 151 (150–152) | 156 (152–158) | 144 (142–146) | 1,036 (1,032–1,039) |
| Replace | 165 (164–169) | 172 (171–174) | 187 (184–189) | 1,430 (1,429–1,432) |
| Side chains | 48.9 (48.6–52.0) | 47.5 (46.5–48.7) | 48.0 (46.5–50.9) | 231 (230–236) |
| Library build | 114 (113–115) | 112 (111–112) | 112 (111–117) | 405 (404–407) |
| Library search, 30 queries | 28.9 (28.4–29.2) | 23.7 (23.5–23.8) | 23.2 (23.0–25.5) | 84.4 (82.0–92.1) |
| TautomerQuery build | 7.83 (7.65–7.91) | 2.70 (2.55–2.75) | 2.29 (2.23–2.35) | 34.5 (33.8–36.7) |
| TautomerQuery match | 217 (213–219) | 67.5 (66.6–68.4) | 65.3 (64.6–66.8) | 187 (164–204) |

## SMARTS sets

946 SMARTS shipped in the RDKit wheel (PAINS, functional groups, R. Lewis)
against 3,000 molecules, 5 blocks, one thread. Every arm returned the same
22,415 matching pairs.

| Arm | Match time, ms |
|---|---:|
| chematic 1.3.14 `SmartsSet` | 649 (646–650) |
| chematic 1.3.12 `SmartsSet` | 631 (629–633) |
| chematic 1.2.13 `SmartsSet` | 664 (663–667) |
| chematic 1.3.14, one `SmartsQuery.matches` call per pair | 1,398 (1,386–1,401) |
| RDKit 2026.9.3 `HasSubstructMatch` loop | 11,020 (11,017–11,064) |

## 3D: one conformer, ETKDG plus MMFF94

300 rows sampled from rows 1,000–9,999 of the RDKit.js corpus, seed 42, 10 s
deadline. Times cover embedding and MMFF94 for the successful molecules;
process start and adding hydrogens are excluded.

| Arm | ok / failed | Declared stereo satisfied | MMFF94 converged | p10 | median | p90 | p99 | mean (ms) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.13 | 297 / 3 | 55 of 55 | 196 | 5.94 | 16.6 | 63.4 | 775 | 45.2 |
| chematic 1.3.12 | 297 / 3 | 55 of 55 | 194 | 5.88 | 16.5 | 63.4 | 775 | 45.0 |
| chematic 1.3.14 | 297 / 3 | 55 of 55 | 194 | 5.93 | 16.4 | 64.0 | 778 | 45.2 |
| chematic 1.3.14 fallback API | 297 / 3 | 55 of 55 | 194 | 5.94 | 16.3 | 63.1 | 775 | 45.1 |
| RDKit 2026.9.3 | 297 / 3 (one timeout) | 55 of 55 | 193 | 20.9 | 35.2 | 98.5 | 819 | 73.0 |

This lane does not measure conformer quality.

## MCS

Five fixed cases, 40 rotating blocks of fresh processes. Every arm produced
RDKit-equivalent queries that match every input. Median repeated search on
prepared molecules, µs:

| Arm | Benzene/toluene | Triangle/chain | Three-input | Bicyclic | Fused aromatic |
|---|---:|---:|---:|---:|---:|
| chematic 1.2.13 | 10.9 | 5.26 | 6.36 | 212 | 12.0 |
| chematic 1.3.12 | 25.1 | 5.59 | 7.94 | 262 | 12.5 |
| chematic 1.3.14 | 17.7 | 5.54 | 7.87 | 153 | 12.4 |
| RDKit 2026.9.3 | 67.2 | 27.2 | 32.5 | 366 | 93.6 |
| RDKit time / 1.3.14 time, paired median | 3.8× | 4.9× | 4.1× | 2.4× | 7.5× |

Five small cases do not describe MCS speed in general.

## Host and reproduction

[Actions run 51861035882](https://github.com/kent-tokyo/chematic/actions/runs/51861035882)
at commit `8c7f5262`, workflow
[`published-comparison.yml`](../../.github/workflows/published-comparison.yml), which calls
[`run_published_comparison.sh`](../../scripts/benchmarks/run_published_comparison.sh).
Two shared `ubuntu-latest` runners with 4 vCPUs, CPython 3.13: an AMD EPYC
9V45 for the million-row workloads and an Intel Xeon Platinum 8573C for the other lanes. Compare arms
within one table only.

| Wheel (cp313, manylinux x86-64) | SHA-256 |
|---|---|
| chematic 1.3.14 | `3c4b9ab4a4df09265b64ce7f71648af09669827ca545b7008d97e67abd236869` |
| chematic 1.3.12 | `e402057801a0aa679dc88a883c981d7d6b631b3622258990089e82aaf9b84c3f` |
| chematic 1.2.13 | `299c6ed65817ca7bc376550379bf97dfa2291420f3d9e15827365cde8a5b640e` |
| RDKit 2026.9.3 | `12543fa43e5aba0188e6bce9275cc9230cc93894fc161de6c50f5d7f31260a8d` |

Million-row input SHA-256 `9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`,
pattern SHA-256 `01e5e50284cb4e6e0bc79b7041b1f0c160d70a087cb3b8c95c21a6ef803d7e32`.

Raw data: [million rows](million.json), [descriptors](speed.json),
[search ChEMBL](search-chembl.json), [search NCI](search-nci.json),
[SMARTS sets](smarts-set.json), [3D](3d.json), [MCS](mcs.json).
