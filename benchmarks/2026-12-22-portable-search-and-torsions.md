# Portable 10M search, Top-10 and torsion atom-order invariance

Run: [workflow 51093442204](https://github.com/kent-tokyo/chematic/actions/runs/51093442204) on a GitHub-hosted runner (4 vCPUs), PubChem CID-SMILES prefix, 2048-bit Morgan radius 2, 20 queries. The chematic build is commit `796edeef` (package version 1.3.11) with the portable snapshot.

## Threshold search, one thread

| Rows | Arm | Index build s | Index file MB | First answer s | Peak RSS GiB | 0.3 median / p95 ms | 0.7 median / p95 ms | Hit-ID differences |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1M | chematic | 9.6 | 135 | 0.97 | 0.38 | 32.70 / 34.85 | 1.62 / 1.95 | 0 |
| 1M | FPSim2 0.7.5 | 333.9 | 115 | 1.94 | 0.59 | 42.92 / 48.54 | 26.51 / 30.61 | 0 |
| 1M | RDKit 2026.09.3 | 121.1 | - | 121.63 | 0.62 | 199.83 / 204.53 | 187.76 / 191.52 | 0 |
| 10M | chematic | 104.0 | 1644 | 6.64 | 3.37 | 173.55 / 222.79 | 10.83 / 12.31 | 0 |
| 10M | FPSim2 0.7.5 | 2377.5 | 1314 | 6.63 | 3.29 | 221.32 / 487.17 | 161.83 / 172.08 | 0 |
| 10M | RDKit 2026.09.3 | 1535.7 | - | 1538.61 | 5.57 | 2607.31 / 2693.29 | 2551.61 / 2602.37 | 0 |

## Top-10 at threshold 0.3, one thread

| Rows | Arm | Median ms | p95 ms | Queries differing from exact |
|---|---|---:|---:|---:|
| 1M | chematic | 25.95 | 33.22 | 0 |
| 1M | FPSim2 | 45.70 | 47.28 | 0 |
| 1M | RDKit | 192.25 | 196.08 | 0 |
| 10M | chematic | 151.01 | 168.13 | 0 |
| 10M | FPSim2 | 227.41 | 244.65 | 0 |
| 10M | RDKit | 2533.51 | 2666.78 | 0 |

## Against the planned targets

| Measure | Target | Measured | Met |
|---|---|---|---|
| 10M index size | 1.5 GB or less | 1.64 GB | no |
| 10M first answer | 7 s or less | 6.64 s | yes |
| 10M peak RSS | 2.7 GiB or less | 3.37 GiB | no |
| Hits identical to exact | all | all | yes |
| 1M Top-10 median / p95 | 5 ms / 6 ms | 25.95 ms / 33.22 ms | no |

## Invariant torsions

1,000 PubChem molecules with a three-membered ring, 6,000 spellings: 0 differences in the invariant torsion fingerprint across atom orders. The RDKit-compatible fingerprint differs on 638 of them.
