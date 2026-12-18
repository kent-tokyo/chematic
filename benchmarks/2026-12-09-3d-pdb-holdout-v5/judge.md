| Arm | seed 1 top-1/5/10 | seed 42 top-1/5/10 | seed 2026 top-1/5/10 | total top-1/5/10 |
|---|---:|---:|---:|---:|
| `chematic-compact10-distance` | 104 / 169 / 185 | 105 / 168 / 187 | 105 / 168 / 187 | 314 / 505 / 559 |
| `chematic-compact10-distance-basin` | 105 / 169 / 185 | 111 / 169 / 187 | 107 / 169 / 187 | 323 / 507 / 559 |
| `rdkit-v3` | 90 / 141 / 168 | 94 / 141 / 167 | 93 / 139 / 160 | 277 / 421 / 495 |
| `rdkit-v3-postmin10` | 90 / 157 / 180 | 94 / 156 / 178 | 93 / 152 / 171 | 277 / 465 / 529 |
| `rdkit-v3-postmin10-distance` | 104 / 170 / 185 | 105 / 168 / 187 | 105 / 168 / 187 | 314 / 506 / 559 |
| `rdkit-v3-prune10` | 96 / 151 / 175 | 89 / 150 / 165 | 88 / 150 / 168 | 273 / 451 / 508 |

RDKit arms: better of the two single-order counts. Per-ligand either-order (v4 rule) top-1: `rdkit-v3` 338, `rdkit-v3-postmin10` 277, `rdkit-v3-postmin10-distance` 314, `rdkit-v3-prune10` 273

Scored in every arm: seed 1: 299/300, seed 42: 299/300, seed 2026: 299/300

Verdict: 1_top1_total_above_every_rdkit = met, 2_top5_total_at_least_every_rdkit = met, 3_no_chematic_timeouts = met
