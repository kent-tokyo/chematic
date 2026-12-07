Molecules: 300; scored in every arm: 298; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-prune10 | rdkit-v4 | chematic | chematic-compact10 | chematic-quality10 | chematic-v4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Outcomes | force_field_unsupported 2, ok 298 | force_field_unsupported 2, ok 298 | force_field_unsupported 2, ok 298 | force_field_unsupported 2, ok 298 | force_field_unsupported 2, ok 298 | error 2, ok 298 | force_field_unsupported 2, ok 298 |
| Short ensembles | 0 | 152 | 0 | 0 | 164 | 0 | 0 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.57 / 69 / 217 | 1.43 / 81 / 229 | 1.53 / 68 / 219 | 1.57 / 69 / 217 | not available | not available | 1.54 / 68 / 219 |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 0.99 / 150 / 277 | 0.91 / 167 / 281 | 0.96 / 160 / 276 | 0.99 / 150 / 277 | not available | not available | 1.00 / 146 / 267 |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.86 / 184 / 283 | 0.84 / 193 / 288 | 0.88 / 189 / 283 | 0.86 / 184 / 283 | not available | not available | 0.85 / 183 / 277 |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.64 / 229 / 294 | 0.84 / 193 / 288 | 0.58 / 238 / 294 | 0.64 / 229 / 294 | not available | not available | 0.63 / 236 / 291 |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.53 / 68 / 213 | 1.41 / 92 / 228 | 1.59 / 69 / 211 | 1.53 / 68 / 213 | 1.41 / 87 / 227 | 1.41 / 86 / 233 | 1.58 / 69 / 211 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 0.95 / 155 / 276 | 0.93 / 168 / 285 | 0.90 / 166 / 275 | 0.95 / 155 / 276 | 0.85 / 190 / 285 | 0.89 / 171 / 279 | 1.04 / 143 / 272 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.77 / 184 / 284 | 0.79 / 191 / 290 | 0.76 / 187 / 284 | 0.77 / 184 / 284 | 0.78 / 204 / 292 | 0.76 / 184 / 283 | 0.82 / 182 / 283 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.58 / 240 / 294 | 0.79 / 191 / 290 | 0.56 / 236 / 294 | 0.58 / 240 / 294 | 0.78 / 204 / 292 | 0.76 / 184 / 283 | 0.58 / 235 / 295 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.41 / 87 | 1.41 / 92 | 1.46 / 83 | 1.41 / 87 | 1.41 / 87 | 1.41 / 86 | 1.45 / 92 |
| Conformers kept at 0.5 Å (median) | 29.0 | 8.0 | 30.0 | 29.0 | 8.0 | 8.0 | 31.0 |
| Returned conformers with status 0 | 97.0% | 99.1% | 96.8% | 97.0% | 99.2% | 98.6% | 97.0% |
| Embed s/molecule median (p90) | 0.670 (2.664) | 0.670 (2.668) | 0.632 (2.105) | 0.601 (2.429) | 1.290 (5.487) | 0.710 (3.124) | 0.816 (2.614) |
| Optimization s/molecule median (p90) | 1.033 (4.736) | 0.196 (2.980) | 1.072 (4.774) | 0.758 (3.309) | 0.000 (0.000) | 0.000 (0.000) | 0.782 (3.361) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.53 / 68 | 1.15 / 120 | 0.95 / 155 | 0.77 / 184 |
| rdkit-v3 | energy | 1.41 / 87 | 1.21 / 121 | 1.12 / 135 | 0.92 / 164 |
| rdkit-v3 | eprune0.5 | 1.41 / 87 | 1.06 / 140 | 0.88 / 172 | 0.72 / 196 |
| rdkit-v3 | eprune1.0 | 1.41 / 87 | 0.98 / 154 | 0.83 / 184 | 0.72 / 207 |
| rdkit-v3-prune10 | seed | 1.41 / 92 | 1.01 / 144 | 0.93 / 168 | 0.79 / 191 |
| rdkit-v3-prune10 | energy | 1.41 / 92 | 1.01 / 144 | 0.93 / 168 | 0.79 / 191 |
| rdkit-v3-prune10 | eprune0.5 | 1.41 / 92 | 1.00 / 148 | 0.90 / 171 | 0.79 / 191 |
| rdkit-v3-prune10 | eprune1.0 | 1.41 / 92 | 0.99 / 152 | 0.91 / 173 | 0.79 / 191 |
| rdkit-v4 | seed | 1.59 / 69 | 1.09 / 133 | 0.90 / 166 | 0.76 / 187 |
| rdkit-v4 | energy | 1.46 / 83 | 1.22 / 112 | 1.09 / 130 | 0.97 / 151 |
| rdkit-v4 | eprune0.5 | 1.46 / 83 | 1.08 / 134 | 0.94 / 156 | 0.72 / 189 |
| rdkit-v4 | eprune1.0 | 1.46 / 83 | 1.02 / 143 | 0.87 / 167 | 0.71 / 198 |
| chematic | seed | 1.53 / 68 | 1.15 / 120 | 0.95 / 155 | 0.77 / 184 |
| chematic | energy | 1.41 / 87 | 1.21 / 121 | 1.12 / 135 | 0.92 / 164 |
| chematic | eprune0.5 | 1.41 / 87 | 1.06 / 140 | 0.88 / 172 | 0.72 / 196 |
| chematic | eprune1.0 | 1.41 / 87 | 0.98 / 154 | 0.83 / 184 | 0.72 / 207 |
| chematic-compact10 | seed | 1.41 / 87 | 0.95 / 161 | 0.85 / 190 | 0.78 / 204 |
| chematic-compact10 | energy | 1.41 / 87 | 0.95 / 161 | 0.85 / 190 | 0.78 / 204 |
| chematic-compact10 | eprune0.5 | 1.41 / 87 | 0.95 / 161 | 0.85 / 190 | 0.78 / 204 |
| chematic-compact10 | eprune1.0 | 1.41 / 87 | 0.95 / 161 | 0.85 / 190 | 0.78 / 204 |
| chematic-quality10 | seed | 1.41 / 86 | 1.00 / 149 | 0.89 / 171 | 0.76 / 184 |
| chematic-quality10 | energy | 1.41 / 86 | 1.17 / 122 | 1.01 / 147 | 0.76 / 184 |
| chematic-quality10 | eprune0.5 | 1.41 / 86 | 1.02 / 146 | 0.89 / 171 | 0.76 / 184 |
| chematic-quality10 | eprune1.0 | 1.41 / 86 | 1.00 / 149 | 0.90 / 170 | 0.76 / 184 |
| chematic-v4 | seed | 1.58 / 69 | 1.16 / 118 | 1.04 / 143 | 0.82 / 182 |
| chematic-v4 | energy | 1.45 / 92 | 1.23 / 121 | 1.12 / 137 | 0.89 / 162 |
| chematic-v4 | eprune0.5 | 1.45 / 92 | 1.07 / 141 | 0.88 / 164 | 0.73 / 193 |
| chematic-v4 | eprune1.0 | 1.45 / 92 | 0.99 / 152 | 0.87 / 170 | 0.74 / 204 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-prune10: first better 165, second better 0, within 0.01 Å 91
- rdkit-v3 vs rdkit-v4: first better 49, second better 58, within 0.01 Å 137
- rdkit-v3-prune10 vs rdkit-v4: first better 20, second better 185, within 0.01 Å 46
- chematic vs rdkit-v3: first better 0, second better 0, within 0.01 Å 298
- chematic vs rdkit-v3-prune10: first better 165, second better 0, within 0.01 Å 91
- chematic vs rdkit-v4: first better 49, second better 58, within 0.01 Å 137
- chematic vs chematic-compact10: first better 154, second better 0, within 0.01 Å 102
- chematic vs chematic-quality10: first better 155, second better 0, within 0.01 Å 100
- chematic vs chematic-v4: first better 56, second better 53, within 0.01 Å 126
- chematic-compact10 vs rdkit-v3: first better 0, second better 154, within 0.01 Å 102
- chematic-compact10 vs rdkit-v3-prune10: first better 76, second better 63, within 0.01 Å 105
- chematic-compact10 vs rdkit-v4: first better 19, second better 170, within 0.01 Å 68
- chematic-compact10 vs chematic-quality10: first better 67, second better 65, within 0.01 Å 130
- chematic-compact10 vs chematic-v4: first better 22, second better 163, within 0.01 Å 65
- chematic-quality10 vs rdkit-v3: first better 0, second better 155, within 0.01 Å 100
- chematic-quality10 vs rdkit-v3-prune10: first better 76, second better 64, within 0.01 Å 110
- chematic-quality10 vs rdkit-v4: first better 17, second better 160, within 0.01 Å 68
- chematic-quality10 vs chematic-v4: first better 20, second better 160, within 0.01 Å 67
- chematic-v4 vs rdkit-v3: first better 53, second better 56, within 0.01 Å 126
- chematic-v4 vs rdkit-v3-prune10: first better 183, second better 21, within 0.01 Å 47
- chematic-v4 vs rdkit-v4: first better 37, second better 52, within 0.01 Å 143
