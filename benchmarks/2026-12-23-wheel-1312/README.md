# Published chematic 1.3.12 and RDKit 2026.9.3, 2026-12-23

The PyPI wheels of chematic **1.3.12**, 1.3.11 and 1.2.13 and of RDKit
2026.9.3, measured on GitHub-hosted Linux runners. It replaces the v1.2.13
comparison of 2026-12-05, which remains in the `v1.3.12` tag.

## Summary

- **Same answers as RDKit.** One million ChEMBL molecules gave the same
  results in all three workloads, including 100 million SMARTS decisions. In
  the other lanes the only differences are 13 edit comparisons on NCI, known
  since v1.2.13.
- **Faster than RDKit in every timed workload but one.** The exception is the
  first ring count on a parsed molecule, because RDKit finds rings while parsing.
- **`TautomerQuery` is fixed.** Version 1.2.13 was slower than RDKit at matching.
  1.3.12 takes 119 ms on ChEMBL, against 272 ms for RDKit and 392 ms for 1.2.13.
- **Slower than 1.2.13 in some places.** Repeated MCS search takes 2.2× the time on
  benzene/toluene, 1.3× on the bicyclic pair and 1.2× on the three-input case.
  Replacing substructures and extracting side chains on ChEMBL take 7% and 15%
  longer. 1.3.11 shows the same times, so the changes came earlier. All are
  still faster than RDKit.
- **1.3.12 and 1.3.11 run at the same speed**, within run-to-run variation.

## One million molecules

Median of three runs per engine, one thread, including SMILES parsing.

| One million ChEMBL 36 SMILES | chematic 1.3.12 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 22.38 s | 727.10 s | 32.5× |
| Morgan fingerprint (radius 2, 2,048 bits) | 13.12 s | 148.15 s | 11.3× |
| TPSA | 8.19 s | 119.35 s | 14.6× |

The slowest and fastest run of each engine differ by at most 1.3%.
Both engines processed all 1,000,000 rows. SMARTS decisions, Morgan bits and
atom counts are identical on every row, and TPSA agrees within 1e-9.

Both engines compiled the patterns beforehand. chematic makes one
`SmartsSet.get_matches` call per molecule and RDKit makes 100
`HasSubstructMatch` calls, so the SMARTS row includes that difference in Python
calls. Process start, file reading and output comparison are not timed.

The input and patterns are those of the [1.3.5 record](../2026-12-13-wheel-135/README.md),
which ran once on an Apple M4. The hosts differ, so the seconds in the two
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
| chematic 1.2.13 | 5.21 (5.16–6.07) | 5.34 (5.27–6.25) | 124 (123–144) | 5.91 (5.86–6.84) | 10.2 (10.1–11.9) | 23.8 (23.7–27.6) | 12.4 (12.4–14.6) | 116 (115–135) |
| chematic 1.3.11 | 4.15 (4.13–4.35) | 4.30 (4.28–4.97) | 117 (117–136) | 4.86 (4.83–5.61) | 8.75 (8.71–10.2) | 21.8 (21.8–25.4) | 11.0 (10.9–12.8) | 112 (111–114) |
| chematic 1.3.12 | 4.14 (4.10–4.26) | 4.26 (4.23–4.36) | 116 (116–121) | 4.82 (4.80–5.17) | 8.75 (8.70–9.68) | 21.8 (21.7–22.0) | 10.9 (10.9–11.1) | 111 (111–131) |
| RDKit 2026.9.3 | 88.1 (87.8–91.0) | 86.5 (86.1–89.7) | 761 (755–810) | 85.4 (84.8–99.7) | 109 (109–131) | 110 (110–130) | 117 (117–137) | 618 (615–624) |

First call on freshly parsed molecules, parsing excluded:

| Package | TPSA | Labute ASA | QED | Rings | Morgan r2 | Morgan r2 chiral | Morgan r3 | MACCS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.13 | 2.04 (2.00–2.27) | 1.97 (1.95–2.26) | 119 (119–139) | 2.98 (2.94–3.34) | 6.37 (6.32–7.40) | 19.7 (19.5–22.8) | 8.73 (8.57–10.1) | 111 (111–123) |
| chematic 1.3.11 | 2.07 (2.03–2.31) | 1.96 (1.95–2.04) | 115 (114–133) | 2.87 (2.84–3.22) | 6.08 (6.03–7.03) | 18.9 (18.9–22.0) | 8.31 (8.20–9.61) | 109 (108–120) |
| chematic 1.3.12 | 2.07 (2.04–2.16) | 1.98 (1.95–2.01) | 113 (113–115) | 2.91 (2.85–3.19) | 6.05 (6.00–6.21) | 19.0 (18.8–19.4) | 8.24 (8.18–8.37) | 108 (108–110) |
| RDKit 2026.9.3 | 5.28 (5.09–5.37) | 3.94 (3.80–4.07) | 648 (644–726) | 0.43 (0.35–0.46) | 26.5 (26.3–27.2) | 26.8 (26.6–30.7) | 33.2 (33.0–37.8) | 516 (510–593) |

Repeated-call timings are in [speed.json](speed.json).

## Substructure search

The first 3,000 rows of the ChEMBL and NCI fixtures after a seed-7 shuffle, 5 blocks.
Outcomes for 1.3.12 against RDKit; 1.3.11 and 1.2.13 have the same ones.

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

| Operation | chematic 1.2.13 | chematic 1.3.11 | chematic 1.3.12 | RDKit 2026.9.3 |
|---|---:|---:|---:|---:|
| Parse | 32.2 (32.0–37.2) | 27.1 (27.0–31.5) | 27.3 (26.8–31.4) | 293 (267–311) |
| SMARTS match | 170 (165–174) | 170 (162–196) | 166 (161–188) | 445 (419–452) |
| Molecule-query match | 166 (163–174) | 153 (147–178) | 149 (147–180) | 444 (361–466) |
| `useChirality=True` match, 20 queries | 194 (189–204) | 169 (164–188) | 170 (167–199) | 334 (290–349) |
| Delete | 280 (274–288) | 286 (279–335) | 291 (286–331) | 1,415 (1,404–1,444) |
| Replace | 433 (421–490) | 463 (461–536) | 465 (463–543) | 2,912 (2,902–3,039) |
| Side chains | 62.6 (59.2–110) | 68.5 (65.3–105) | 71.8 (68.7–114) | 358 (357–399) |
| Library build | 192 (174–204) | 173 (172–201) | 173 (172–202) | 594 (593–604) |
| Library search, 30 queries | 37.2 (35.4–41.3) | 31.4 (30.4–34.9) | 30.4 (30.3–34.6) | 139 (121–158) |
| TautomerQuery build | 6.16 (5.98–6.92) | 2.10 (1.97–2.45) | 2.02 (1.99–2.43) | 25.1 (24.5–27.3) |
| TautomerQuery match | 392 (370–429) | 116 (115–137) | 119 (116–137) | 272 (204–284) |

NCI:

| Operation | chematic 1.2.13 | chematic 1.3.11 | chematic 1.3.12 | RDKit 2026.9.3 |
|---|---:|---:|---:|---:|
| Parse | 29.0 (28.9–29.2) | 22.4 (22.2–25.1) | 22.1 (22.0–22.2) | 126 (125–127) |
| SMARTS match | 105 (102–107) | 102 (100–120) | 100 (98.4–111) | 262 (246–274) |
| Molecule-query match | 106 (104–130) | 102 (100–121) | 103 (101–119) | 256 (239–265) |
| `useChirality=True` match, 20 queries | 97.5 (96.4–99.0) | 76.0 (73.5–87.5) | 82.8 (75.0–88.0) | 164 (157–185) |
| Delete | 107 (102–107) | 112 (106–124) | 109 (106–128) | 729 (716–807) |
| Replace | 119 (114–130) | 123 (119–131) | 119 (118–138) | 1,026 (1,016–1,175) |
| Side chains | 34.9 (33.9–40.1) | 33.0 (32.3–33.9) | 33.1 (32.5–35.5) | 185 (177–216) |
| Library build | 79.8 (79.6–95.7) | 78.9 (78.6–79.1) | 78.7 (78.3–79.2) | 283 (280–330) |
| Library search, 30 queries | 21.9 (21.7–24.8) | 17.9 (17.7–18.1) | 17.9 (17.6–18.2) | 64.9 (59.7–72.1) |
| TautomerQuery build | 5.55 (5.36–6.13) | 1.94 (1.88–2.05) | 1.87 (1.84–1.89) | 24.0 (23.8–25.5) |
| TautomerQuery match | 154 (150–174) | 48.3 (47.8–48.6) | 48.2 (48.1–49.6) | 128 (121–135) |

## SMARTS sets

946 SMARTS shipped in the RDKit wheel (PAINS, functional groups, R. Lewis)
against 3,000 molecules, 5 blocks, one thread. Every arm returned the same
22,415 matching pairs.

| Arm | Match time, ms |
|---|---:|
| chematic 1.3.12 `SmartsSet` | 462 (437–479) |
| chematic 1.3.11 `SmartsSet` | 446 (443–451) |
| chematic 1.2.13 `SmartsSet` | 465 (463–504) |
| chematic 1.3.12, one `SmartsQuery.matches` call per pair | 1,028 (967–1,082) |
| RDKit 2026.9.3 `HasSubstructMatch` loop | 7,950 (7,786–8,135) |

## 3D: one conformer, ETKDG plus MMFF94

300 rows sampled from rows 1,000–9,999 of the RDKit.js corpus, seed 42, 10 s
deadline. Times cover embedding and MMFF94 for the 297 successful molecules;
process start and adding hydrogens are excluded.

| Arm | ok / failed | Declared stereo satisfied | MMFF94 converged | p10 | median | p90 | p99 | mean (ms) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| chematic 1.2.13 | 297 / 3 | 55 of 55 | 196 | 4.43 | 12.3 | 44.6 | 575 | 33.5 |
| chematic 1.3.11 | 297 / 3 | 55 of 55 | 194 | 4.52 | 12.0 | 46.5 | 577 | 33.9 |
| chematic 1.3.12 | 297 / 3 | 55 of 55 | 194 | 4.46 | 12.4 | 44.6 | 568 | 33.3 |
| chematic 1.3.12 fallback API | 297 / 3 | 55 of 55 | 194 | 4.56 | 12.0 | 44.8 | 568 | 33.2 |
| RDKit 2026.9.3 | 297 / 3 | 55 of 55 | 193 | 15.8 | 26.0 | 69.6 | 582 | 54.1 |

The same three rows fail in every arm; one of them is the only other molecule
with declared stereo. In the slowest 1%, chematic and RDKit take about as long.
This lane does not measure conformer quality.

## MCS

Five fixed cases, 40 rotating blocks of fresh processes. Every arm produced
RDKit-equivalent queries that match every input. Median repeated search on
prepared molecules, µs:

| Arm | Benzene/toluene | Triangle/chain | Three-input | Bicyclic | Fused aromatic |
|---|---:|---:|---:|---:|---:|
| chematic 1.2.13 | 7.83 | 3.79 | 4.57 | 153 | 8.57 |
| chematic 1.3.11 | 17.5 | 3.92 | 6.02 | 198 | 9.46 |
| chematic 1.3.12 | 16.8 | 3.88 | 5.58 | 196 | 8.78 |
| RDKit 2026.9.3 | 50.1 | 19.0 | 22.8 | 265 | 65.4 |
| RDKit time / 1.3.12 time, paired median | 2.8× | 4.9× | 4.2× | 1.3× | 7.7× |

Five small cases do not describe MCS speed in general.

## Host and reproduction

[Actions run 51262349641](https://github.com/kent-tokyo/chematic/actions/runs/51262349641)
at commit `70c446b5`, workflow
[`published-comparison.yml`](../../.github/workflows/published-comparison.yml), which calls
[`run_published_comparison.sh`](../../scripts/benchmarks/run_published_comparison.sh).
Two shared `ubuntu-latest` runners with 4 vCPUs, CPython 3.13.18: an AMD EPYC
9V74 for the million-row workloads and an Intel Xeon 6973P-C for the other lanes. Compare arms
within one table only.

| Wheel (cp313, manylinux x86-64) | SHA-256 |
|---|---|
| chematic 1.3.12 | `e402057801a0aa679dc88a883c981d7d6b631b3622258990089e82aaf9b84c3f` |
| chematic 1.3.11 | `865008d724d09a723c7dded176a3316db2c8ade823790e674a5b851914d9ed6f` |
| chematic 1.2.13 | `299c6ed65817ca7bc376550379bf97dfa2291420f3d9e15827365cde8a5b640e` |
| RDKit 2026.9.3 | `12543fa43e5aba0188e6bce9275cc9230cc93894fc161de6c50f5d7f31260a8d` |

Million-row input SHA-256 `9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`,
pattern SHA-256 `833bb607b825de50a7ebc3cd912f5fec6b95291e68092a4d91bfd30f8e05894e`.

Raw data: [million rows](million.json), [descriptors](speed.json),
[search ChEMBL](search-chembl.json), [search NCI](search-nci.json),
[SMARTS sets](smarts-set.json), [3D](3d.json), [MCS](mcs.json).
