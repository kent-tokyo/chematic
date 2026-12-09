| Arm | seed 1 top-1/5/10 | seed 42 top-1/5/10 | seed 2026 top-1/5/10 | total top-1/5/10 |
|---|---:|---:|---:|---:|
| `chematic-compact10` | 77 / 149 / 161 | 79 / 150 / 169 | 84 / 149 / 170 | 240 / 448 / 500 |
| `chematic-compact10-distance` | 85 / 161 / 172 | 80 / 160 / 175 | 79 / 155 / 171 | 244 / 476 / 518 |
| `rdkit-v3` | 93 / 156 / 173 | 99 / 147 / 163 | 97 / 153 / 171 | 289 / 456 / 507 |
| `rdkit-v3-postmin10` | 77 / 149 / 161 | 79 / 150 / 169 | 84 / 149 / 170 | 240 / 448 / 500 |
| `rdkit-v3-postmin10-distance` | 85 / 161 / 172 | 80 / 160 / 175 | 79 / 155 / 171 | 244 / 476 / 518 |
| `rdkit-v3-prune10` | 84 / 146 / 168 | 83 / 145 / 164 | 87 / 143 / 161 | 254 / 434 / 493 |

Scored in every arm: seed 1: 300/300, seed 42: 300/300, seed 2026: 300/300
Same recipe identical (top-1 and best RMSD within 0.01 Å): seed 1: 300/300, seed 42: 300/300, seed 2026: 300/300

Verdict: 1_same_recipe_parity = met, 2_distance_recipe_beats_constant_rdkit = NOT met, 3_no_chematic_timeouts = met
