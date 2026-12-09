# Depiction holdout results (2026-12-09)

Run [48384253391](https://github.com/kent-tokyo/chematic/actions/runs/48384253391)
of `depiction-holdout.yml` on main `f6da4ae3` (contains #1842 and #1843),
chematic 1.3.4 (built from that commit), RDKit 2026.09.3, Indigo 1.49.0.
Protocol: [PROTOCOL.md](PROTOCOL.md), pre-registered in #1845 before the run.

**Both sets pass.** The sets are now exposed and are not reused as unseen.

## Set M: 6000 random PubChem CIDs (seed 20261209)

6000 of 6000 CIDs returned SMILES; 3 rows dropped (RDKit could not read
them), 5,997 scored.

| rows (of 5,997) | chematic | RDKit | Indigo |
|---|---:|---:|---:|
| clean (no clash, no crossing) | **5,893** | 5,864 | 5,853 |
| with a clash | **21** | 68 | 42 |
| with a crossing | **92** | 120 | 125 |
| bond-length spread > 0.2 | **45** | 197 | 115 |
| narrow fork (reported only) | 38 | 2 | 4 |

Bridged subset (196 rows): clean 116 / 99 / 87, clash 5 / 40 / 18,
crossing 78 / 92 / 105. Not bridged (5,801): clean 5,777 / 5,765 / 5,766.

Pass M: criteria 1-4 met against both RDKit and Indigo.

## Set R: USPTO-50k test split, atom-mapped

MHN file sha256 be7a15e6… (checked); retrosim `data_processed.csv` at commit
`0a272f0b5de833c448f41491e81e4dc00b4d85b0`, sha256
`7c24efb48d83469fde75ac2495d9d2b3e51017855d88df445bbc23aa135cb845`.
Join: 4,895 test reactions (427 retrosim rows without an MHN product, 301
with a product in several splits, left out); 1 skipped without a kept core,
4,894 scored, 0 errors for every engine.

| reactions (of 4,894) | chematic | RDKit | RDKit matched | Indigo |
|---|---:|---:|---:|---:|
| consistent (shift < 0.1) | **4,708** | 533 | 4,894 | 961 |
| median kept-atom shift | 0.0 | 1.06 | 0.0 | 1.90 |
| product with a clash | **2** | 16 | 66 | 5 |
| product with a crossing | 35 | 51 | 93 | 35 |
| product bond spread > 0.2 | **23** | 105 | 244 | 58 |
| product clean | **4,858** | 4,839 | 4,777 | 4,857 |

RDKit matched = `GenerateDepictionMatching2DStructure` on the reactant's
coordinates, consistent by construction (not compared in criterion 1); it
pays for that with the most clashes and crossings.

Pass R: (1) 4,708 > 533 and > 961; (2) 2 ≤ 16, 66, 5; (3) 4,858 ≥ 4,839,
4,777, 4,857. The margin over Indigo on clean products is one reaction.

## Limits

- chematic still leaves more narrow forks than RDKit or Indigo (38 vs 2 / 4).
- 186 of 4,894 reactions are not consistent in chematic: the product's own
  layout was kept because the template layout had more defects, or the
  reaction closes a ring.
- These are geometric measures, not the external evaluator's score.
