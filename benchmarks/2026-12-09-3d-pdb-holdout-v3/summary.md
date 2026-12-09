Molecules: 300; scored in every arm: 300; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-prune10 | chematic | chematic-compact10 | chematic-compact10-distance |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 |
| Short ensembles | 0 | 172 | 166 | 0 | 172 | 300 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.50 / 62 / 233 | 1.50 / 68 / 236 | 1.50 / 63 / 233 | 1.50 / 62 / 233 | not available | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.05 / 136 / 274 | 0.95 / 162 / 275 | 0.96 / 163 / 279 | 1.05 / 136 / 274 | not available | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.90 / 178 / 285 | 0.90 / 180 / 281 | 0.88 / 192 / 284 | 0.90 / 178 / 285 | not available | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.67 / 241 / 292 | 0.90 / 180 / 281 | 0.88 / 192 / 284 | 0.67 / 241 / 292 | not available | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.50 / 79 / 228 | 1.46 / 77 / 225 | 1.46 / 84 / 226 | 1.50 / 79 / 228 | 1.46 / 77 / 225 | 1.42 / 86 / 227 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 0.96 / 158 / 278 | 0.84 / 190 / 279 | 0.94 / 166 / 281 | 0.96 / 158 / 278 | 0.84 / 190 / 279 | 0.80 / 193 / 280 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.80 / 195 / 285 | 0.80 / 210 / 289 | 0.82 / 192 / 287 | 0.80 / 195 / 285 | 0.80 / 210 / 289 | 0.72 / 216 / 291 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.60 / 247 / 296 | 0.80 / 210 / 289 | 0.82 / 192 / 287 | 0.60 / 247 / 296 | 0.80 / 210 / 289 | 0.72 / 216 / 291 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.45 / 78 | 1.46 / 77 | 1.46 / 84 | 1.45 / 78 | 1.46 / 77 | 1.42 / 86 |
| Conformers kept at 0.5 Å (median) | 26.0 | 8.0 | 8.0 | 26.0 | 8.0 | 8.0 |
| Returned conformers with status 0 | 97.7% | 100.0% | 100.0% | 97.7% | 100.0% | 100.0% |
| Embed s/molecule median (p90) | 0.617 (2.250) | 0.598 (2.206) | 0.611 (2.236) | 0.527 (1.962) | 1.240 (4.562) | 1.166 (4.398) |
| Optimization s/molecule median (p90) | 0.997 (3.812) | 0.965 (3.787) | 0.168 (2.357) | 0.691 (2.690) | 0.000 (0.000) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.50 / 79 | 1.09 / 135 | 0.96 / 158 | 0.80 / 195 |
| rdkit-v3 | energy | 1.45 / 78 | 1.20 / 114 | 1.06 / 138 | 0.93 / 162 |
| rdkit-v3 | eprune0.5 | 1.45 / 78 | 1.08 / 134 | 0.91 / 167 | 0.71 / 205 |
| rdkit-v3 | eprune1.0 | 1.45 / 78 | 0.99 / 152 | 0.82 / 186 | 0.71 / 212 |
| rdkit-v3-postmin10 | seed | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| rdkit-v3-postmin10 | energy | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| rdkit-v3-postmin10 | eprune0.5 | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| rdkit-v3-postmin10 | eprune1.0 | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| rdkit-v3-prune10 | seed | 1.46 / 84 | 1.08 / 141 | 0.94 / 166 | 0.82 / 192 |
| rdkit-v3-prune10 | energy | 1.46 / 84 | 1.08 / 141 | 0.94 / 166 | 0.82 / 192 |
| rdkit-v3-prune10 | eprune0.5 | 1.46 / 84 | 1.03 / 146 | 0.91 / 172 | 0.82 / 192 |
| rdkit-v3-prune10 | eprune1.0 | 1.46 / 84 | 0.97 / 153 | 0.91 / 174 | 0.82 / 192 |
| chematic | seed | 1.50 / 79 | 1.09 / 135 | 0.96 / 158 | 0.80 / 195 |
| chematic | energy | 1.45 / 78 | 1.20 / 114 | 1.06 / 138 | 0.93 / 162 |
| chematic | eprune0.5 | 1.45 / 78 | 1.08 / 134 | 0.91 / 167 | 0.71 / 205 |
| chematic | eprune1.0 | 1.45 / 78 | 0.99 / 152 | 0.82 / 186 | 0.71 / 212 |
| chematic-compact10 | seed | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| chematic-compact10 | energy | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| chematic-compact10 | eprune0.5 | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| chematic-compact10 | eprune1.0 | 1.46 / 77 | 0.97 / 157 | 0.84 / 190 | 0.80 / 210 |
| chematic-compact10-distance | seed | 1.42 / 86 | 0.91 / 169 | 0.80 / 193 | 0.72 / 216 |
| chematic-compact10-distance | energy | 1.42 / 86 | 0.91 / 169 | 0.80 / 193 | 0.72 / 216 |
| chematic-compact10-distance | eprune0.5 | 1.42 / 86 | 0.91 / 169 | 0.80 / 193 | 0.72 / 216 |
| chematic-compact10-distance | eprune1.0 | 1.42 / 86 | 0.91 / 169 | 0.80 / 193 | 0.72 / 216 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 158, second better 0, within 0.01 Å 98
- rdkit-v3 vs rdkit-v3-prune10: first better 168, second better 0, within 0.01 Å 101
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 87, second better 65, within 0.01 Å 99
- chematic vs rdkit-v3: first better 1, second better 0, within 0.01 Å 299
- chematic vs rdkit-v3-postmin10: first better 159, second better 0, within 0.01 Å 97
- chematic vs rdkit-v3-prune10: first better 169, second better 0, within 0.01 Å 100
- chematic vs chematic-compact10: first better 159, second better 0, within 0.01 Å 97
- chematic vs chematic-compact10-distance: first better 143, second better 40, within 0.01 Å 20
- chematic-compact10 vs rdkit-v3: first better 0, second better 158, within 0.01 Å 97
- chematic-compact10 vs rdkit-v3-postmin10: first better 0, second better 0, within 0.01 Å 299
- chematic-compact10 vs rdkit-v3-prune10: first better 87, second better 65, within 0.01 Å 98
- chematic-compact10 vs chematic-compact10-distance: first better 55, second better 109, within 0.01 Å 28
- chematic-compact10-distance vs rdkit-v3: first better 40, second better 142, within 0.01 Å 20
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 108, second better 55, within 0.01 Å 28
- chematic-compact10-distance vs rdkit-v3-prune10: first better 130, second better 67, within 0.01 Å 14
