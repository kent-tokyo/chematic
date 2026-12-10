| Arm | seed 1 top-1/5/10 | seed 42 top-1/5/10 | seed 2026 top-1/5/10 | total top-1/5/10 |
|---|---:|---:|---:|---:|
| `chematic-compact10-distance` | 92 / 161 / 177 | 95 / 158 / 174 | 95 / 160 / 169 | 282 / 479 / 520 |
| `chematic-compact10-distance-basin` | 96 / 161 / 177 | 93 / 158 / 174 | 101 / 160 / 169 | 290 / 479 / 520 |
| `rdkit-v3` | 89 / 142 / 165 | 85 / 133 / 158 | 83 / 134 / 155 | 257 / 409 / 478 |
| `rdkit-v3-postmin10` | 89 / 158 / 171 | 85 / 154 / 167 | 83 / 153 / 166 | 257 / 465 / 504 |
| `rdkit-v3-postmin10-distance` | 92 / 161 / 177 | 95 / 158 / 174 | 95 / 160 / 169 | 282 / 479 / 520 |
| `rdkit-v3-prune10` | 93 / 148 / 169 | 88 / 144 / 162 | 81 / 149 / 162 | 262 / 441 / 493 |

RDKit arms: better of the two single-order counts. Per-ligand either-order (v4 rule) top-1: `rdkit-v3` 331, `rdkit-v3-postmin10` 257, `rdkit-v3-postmin10-distance` 282, `rdkit-v3-prune10` 262

Scored in every arm: seed 1: 300/300, seed 42: 300/300, seed 2026: 300/300

Verdict: 1_top5_total_at_least_energy_first_and_every_rdkit = met, 2_top10_total_at_least_energy_first_and_every_rdkit = met, 3_top1_total_at_least_energy_first = met, 4_no_chematic_timeouts = met

Secondary (reported, not judged): top1_total_above_every_rdkit = yes, top1_total_above_energy_first = yes
