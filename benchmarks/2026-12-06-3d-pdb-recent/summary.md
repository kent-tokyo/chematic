Molecules: 300; scored in every arm: 298; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-prune10 | rdkit-v4 | chematic | chematic-compact10 | chematic-quality10 | chematic-v4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | error 2, ok 298 | ok 300 |
| Short ensembles | 0 | 150 | 0 | 0 | 171 | 0 | 0 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.50 / 70 / 219 | 1.41 / 71 / 232 | 1.59 / 58 / 218 | 1.50 / 70 / 219 | 1.39 / 87 / 230 | 1.43 / 81 / 228 | 1.57 / 59 / 217 |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.01 / 144 / 267 | 0.96 / 156 / 279 | 1.05 / 134 / 263 | 1.01 / 144 / 267 | 0.89 / 180 / 283 | 0.93 / 165 / 276 | 1.07 / 136 / 266 |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.88 / 176 / 280 | 0.91 / 180 / 283 | 0.92 / 165 / 274 | 0.88 / 176 / 280 | 0.81 / 201 / 287 | 0.84 / 185 / 283 | 0.90 / 171 / 275 |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.66 / 223 / 292 | 0.91 / 180 / 283 | 0.66 / 221 / 290 | 0.66 / 223 / 292 | 0.81 / 201 / 287 | 0.84 / 185 / 283 | 0.65 / 224 / 289 |
| Best of 1 (MMFF): median Å / ≤1 Å / ≤2 Å | 1.51 / 80 / 219 | 1.40 / 88 / 234 | 1.54 / 68 / 219 | 1.51 / 80 / 219 | 1.39 / 87 / 230 | 1.43 / 81 / 228 | 1.54 / 69 / 217 |
| Best of 5 (MMFF): median Å / ≤1 Å / ≤2 Å | 0.99 / 152 / 271 | 0.94 / 164 / 279 | 1.05 / 138 / 273 | 0.99 / 152 / 271 | 0.89 / 180 / 283 | 0.93 / 165 / 276 | 0.95 / 160 / 267 |
| Best of 10 (MMFF): median Å / ≤1 Å / ≤2 Å | 0.85 / 182 / 284 | 0.87 / 186 / 285 | 0.87 / 170 / 282 | 0.85 / 182 / 284 | 0.81 / 201 / 287 | 0.84 / 185 / 283 | 0.85 / 183 / 280 |
| Best of 50 (MMFF): median Å / ≤1 Å / ≤2 Å | 0.61 / 233 / 293 | 0.87 / 186 / 285 | 0.60 / 232 / 295 | 0.61 / 233 / 293 | 0.81 / 201 / 287 | 0.84 / 185 / 283 | 0.60 / 233 / 293 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.39 / 87 | 1.40 / 88 | 1.43 / 81 | 1.39 / 87 | 1.39 / 87 | 1.43 / 81 | 1.42 / 82 |
| Conformers kept at 0.5 Å (median) | 31.0 | 8.0 | 32.0 | 31.0 | 8.0 | 8.0 | 32.0 |
| MMFF converged | 97.7% | 99.8% | 97.5% | 97.7% | 99.8% | 99.1% | 97.5% |
| Embed s/molecule median (p90) | 0.725 (2.531) | 0.724 (2.425) | 0.660 (2.090) | 0.653 (2.139) | 1.418 (5.220) | 0.787 (2.603) | 0.917 (2.696) |
| MMFF s/molecule median (p90) | 1.098 (4.170) | 0.193 (2.722) | 1.129 (4.216) | 0.783 (3.125) | 0.000 (0.000) | 0.000 (0.000) | 0.805 (3.033) |

First k MMFF conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.51 / 80 | 1.07 / 135 | 0.99 / 152 | 0.85 / 182 |
| rdkit-v3 | energy | 1.39 / 87 | 1.19 / 110 | 1.06 / 130 | 0.97 / 161 |
| rdkit-v3 | eprune0.5 | 1.39 / 87 | 1.09 / 125 | 0.96 / 158 | 0.77 / 197 |
| rdkit-v3 | eprune1.0 | 1.39 / 87 | 1.05 / 135 | 0.91 / 165 | 0.75 / 204 |
| rdkit-v3-prune10 | seed | 1.40 / 88 | 1.04 / 140 | 0.94 / 164 | 0.87 / 186 |
| rdkit-v3-prune10 | energy | 1.40 / 88 | 1.04 / 140 | 0.94 / 164 | 0.87 / 186 |
| rdkit-v3-prune10 | eprune0.5 | 1.40 / 88 | 1.01 / 144 | 0.93 / 166 | 0.87 / 186 |
| rdkit-v3-prune10 | eprune1.0 | 1.40 / 88 | 1.01 / 145 | 0.92 / 170 | 0.87 / 186 |
| rdkit-v4 | seed | 1.54 / 68 | 1.17 / 120 | 1.05 / 138 | 0.87 / 170 |
| rdkit-v4 | energy | 1.43 / 81 | 1.19 / 113 | 1.11 / 130 | 0.97 / 159 |
| rdkit-v4 | eprune0.5 | 1.43 / 81 | 1.11 / 131 | 0.97 / 160 | 0.80 / 191 |
| rdkit-v4 | eprune1.0 | 1.43 / 81 | 1.04 / 142 | 0.93 / 170 | 0.72 / 198 |
| chematic | seed | 1.51 / 80 | 1.07 / 135 | 0.99 / 152 | 0.85 / 182 |
| chematic | energy | 1.39 / 87 | 1.19 / 110 | 1.06 / 130 | 0.97 / 161 |
| chematic | eprune0.5 | 1.39 / 87 | 1.09 / 125 | 0.96 / 158 | 0.77 / 197 |
| chematic | eprune1.0 | 1.39 / 87 | 1.05 / 135 | 0.91 / 165 | 0.75 / 204 |
| chematic-compact10 | seed | 1.39 / 87 | 1.00 / 149 | 0.89 / 180 | 0.81 / 201 |
| chematic-compact10 | energy | 1.39 / 87 | 1.00 / 149 | 0.89 / 180 | 0.81 / 201 |
| chematic-compact10 | eprune0.5 | 1.39 / 87 | 1.00 / 149 | 0.89 / 180 | 0.81 / 201 |
| chematic-compact10 | eprune1.0 | 1.39 / 87 | 1.00 / 149 | 0.89 / 180 | 0.81 / 201 |
| chematic-quality10 | seed | 1.43 / 81 | 1.04 / 132 | 0.93 / 165 | 0.84 / 185 |
| chematic-quality10 | energy | 1.43 / 81 | 1.18 / 109 | 1.02 / 139 | 0.84 / 185 |
| chematic-quality10 | eprune0.5 | 1.43 / 81 | 1.05 / 129 | 0.94 / 164 | 0.84 / 185 |
| chematic-quality10 | eprune1.0 | 1.43 / 81 | 1.04 / 132 | 0.93 / 164 | 0.84 / 185 |
| chematic-v4 | seed | 1.54 / 69 | 1.16 / 130 | 0.95 / 160 | 0.85 / 183 |
| chematic-v4 | energy | 1.42 / 82 | 1.17 / 110 | 1.07 / 129 | 0.97 / 160 |
| chematic-v4 | eprune0.5 | 1.42 / 82 | 1.07 / 130 | 0.95 / 157 | 0.76 / 190 |
| chematic-v4 | eprune1.0 | 1.42 / 82 | 1.05 / 138 | 0.89 / 167 | 0.73 / 199 |

Paired best-of-all MMFF RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-prune10: first better 165, second better 0, within 0.01 Å 98
- rdkit-v3 vs rdkit-v4: first better 52, second better 53, within 0.01 Å 130
- rdkit-v3-prune10 vs rdkit-v4: first better 17, second better 171, within 0.01 Å 63
- chematic vs rdkit-v3: first better 0, second better 0, within 0.01 Å 297
- chematic vs rdkit-v3-prune10: first better 165, second better 0, within 0.01 Å 97
- chematic vs rdkit-v4: first better 52, second better 53, within 0.01 Å 129
- chematic vs chematic-compact10: first better 152, second better 0, within 0.01 Å 99
- chematic vs chematic-quality10: first better 147, second better 0, within 0.01 Å 115
- chematic vs chematic-v4: first better 54, second better 51, within 0.01 Å 130
- chematic-compact10 vs rdkit-v3: first better 0, second better 151, within 0.01 Å 99
- chematic-compact10 vs rdkit-v3-prune10: first better 68, second better 49, within 0.01 Å 123
- chematic-compact10 vs rdkit-v4: first better 21, second better 161, within 0.01 Å 56
- chematic-compact10 vs chematic-quality10: first better 63, second better 65, within 0.01 Å 118
- chematic-compact10 vs chematic-v4: first better 23, second better 164, within 0.01 Å 54
- chematic-quality10 vs rdkit-v3: first better 0, second better 147, within 0.01 Å 115
- chematic-quality10 vs rdkit-v3-prune10: first better 79, second better 59, within 0.01 Å 98
- chematic-quality10 vs rdkit-v4: first better 16, second better 159, within 0.01 Å 69
- chematic-quality10 vs chematic-v4: first better 20, second better 164, within 0.01 Å 74
- chematic-v4 vs rdkit-v3: first better 51, second better 54, within 0.01 Å 131
- chematic-v4 vs rdkit-v3-prune10: first better 169, second better 18, within 0.01 Å 66
- chematic-v4 vs rdkit-v4: first better 53, second better 47, within 0.01 Å 143
