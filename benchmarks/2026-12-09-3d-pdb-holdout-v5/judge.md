| Arm | seed 1 top-1/5/10 | seed 42 top-1/5/10 | seed 2026 top-1/5/10 | total top-1/5/10 |
|---|---:|---:|---:|---:|
| `chematic-compact10-distance` | 103 / 168 / 184 | 104 / 168 / 187 | 105 / 168 / 187 | 312 / 504 / 558 |
| `chematic-compact10-distance-basin` | 103 / 161 / 180 | 107 / 166 / 183 | 105 / 165 / 183 | 315 / 492 / 546 |
| `rdkit-v3` | 90 / 141 / 168 | 94 / 141 / 167 | 94 / 139 / 160 | 278 / 421 / 495 |
| `rdkit-v3-postmin10` | 90 / 157 / 180 | 94 / 156 / 178 | 94 / 152 / 171 | 278 / 465 / 529 |
| `rdkit-v3-postmin10-distance` | 103 / 169 / 184 | 104 / 168 / 187 | 105 / 168 / 187 | 312 / 505 / 558 |
| `rdkit-v3-prune10` | 96 / 151 / 175 | 90 / 150 / 165 | 89 / 150 / 168 | 275 / 451 / 508 |

RDKit arms: better of the two single-order counts. Per-ligand either-order (v4 rule) top-1: `rdkit-v3` 338, `rdkit-v3-postmin10` 278, `rdkit-v3-postmin10-distance` 312, `rdkit-v3-prune10` 275

Scored in every arm: seed 1: 299/300, seed 42: 299/300, seed 2026: 299/300

Verdict: 1_top1_total_above_every_rdkit = met, 2_top5_total_at_least_every_rdkit = NOT met, 3_no_chematic_timeouts = met
