Molecules: 300; scored in every arm: 299; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic | chematic-compact10-distance |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 299, timeout 1 | error 1, ok 299 | embedding_failed 1, ok 299 | ok 299, timeout 1 | embedding_failed 1, ok 299 | embedding_failed 1, ok 299 |
| Short ensembles | 1 | 187 | 299 | 175 | 1 | 299 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.37 / 94 / 219 | 1.28 / 112 / 229 | 1.37 / 106 / 232 | 1.25 / 114 / 231 | 1.37 / 94 / 219 | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 0.95 / 156 / 271 | 0.92 / 166 / 271 | 0.92 / 170 / 268 | 0.90 / 168 / 271 | 0.95 / 156 / 271 | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.82 / 181 / 279 | 0.87 / 176 / 274 | 0.89 / 181 / 273 | 0.84 / 187 / 274 | 0.82 / 181 / 279 | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.60 / 214 / 285 | 0.87 / 176 / 274 | 0.89 / 181 / 273 | 0.84 / 187 / 274 | 0.60 / 214 / 285 | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.33 / 108 / 221 | 1.31 / 114 / 227 | 1.31 / 107 / 229 | 1.28 / 118 / 223 | 1.33 / 108 / 221 | 1.31 / 107 / 229 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 0.95 / 162 / 270 | 0.84 / 182 / 272 | 0.85 / 193 / 271 | 0.87 / 176 / 268 | 0.95 / 162 / 270 | 0.85 / 193 / 271 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.80 / 188 / 281 | 0.82 / 200 / 279 | 0.81 / 210 / 282 | 0.83 / 198 / 277 | 0.80 / 188 / 281 | 0.81 / 210 / 282 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.60 / 227 / 291 | 0.82 / 200 / 279 | 0.81 / 210 / 282 | 0.83 / 198 / 277 | 0.60 / 227 / 291 | 0.81 / 210 / 282 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.31 / 114 | 1.31 / 114 | 1.31 / 107 | 1.28 / 118 | 1.31 / 114 | 1.31 / 107 |
| Conformers kept at 0.5 Å (median) | 28 | 6 | 6 | 6 | 28 | 6 |
| Returned conformers with status 0 | 97.1% | 99.0% | 98.9% | 99.1% | 97.1% | 98.9% |
| Embed s/molecule median (p90) | 0.629 (2.451) | 0.603 (2.479) | 0.633 (2.442) | 0.605 (2.462) | 0.547 (2.099) | 1.241 (4.844) |
| Optimization s/molecule median (p90) | 1.050 (4.206) | 1.046 (4.332) | 1.040 (3.885) | 0.161 (2.983) | 0.758 (2.890) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.33 / 108 | 1.06 / 147 | 0.95 / 162 | 0.80 / 188 |
| rdkit-v3 | energy | 1.31 / 114 | 1.01 / 148 | 0.94 / 160 | 0.86 / 179 |
| rdkit-v3 | eprune0.5 | 1.31 / 114 | 0.94 / 159 | 0.88 / 170 | 0.75 / 195 |
| rdkit-v3 | eprune1.0 | 1.31 / 114 | 0.92 / 166 | 0.86 / 177 | 0.73 / 197 |
| rdkit-v3-postmin10 | seed | 1.31 / 114 | 0.92 / 169 | 0.84 / 182 | 0.82 / 200 |
| rdkit-v3-postmin10 | energy | 1.31 / 114 | 0.92 / 169 | 0.83 / 182 | 0.82 / 200 |
| rdkit-v3-postmin10 | eprune0.5 | 1.31 / 114 | 0.92 / 169 | 0.83 / 182 | 0.82 / 200 |
| rdkit-v3-postmin10 | eprune1.0 | 1.31 / 114 | 0.92 / 169 | 0.83 / 182 | 0.82 / 200 |
| rdkit-v3-postmin10-distance | seed | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |
| rdkit-v3-postmin10-distance | energy | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |
| rdkit-v3-prune10 | seed | 1.28 / 118 | 0.99 / 157 | 0.87 / 176 | 0.83 / 198 |
| rdkit-v3-prune10 | energy | 1.28 / 118 | 0.99 / 157 | 0.87 / 176 | 0.83 / 198 |
| rdkit-v3-prune10 | eprune0.5 | 1.28 / 118 | 0.99 / 157 | 0.87 / 177 | 0.83 / 198 |
| rdkit-v3-prune10 | eprune1.0 | 1.28 / 118 | 0.96 / 159 | 0.87 / 177 | 0.83 / 198 |
| chematic | seed | 1.33 / 108 | 1.06 / 147 | 0.95 / 162 | 0.80 / 188 |
| chematic | energy | 1.31 / 114 | 1.01 / 148 | 0.94 / 160 | 0.86 / 179 |
| chematic | eprune0.5 | 1.31 / 114 | 0.94 / 159 | 0.88 / 170 | 0.75 / 195 |
| chematic | eprune1.0 | 1.31 / 114 | 0.92 / 166 | 0.86 / 177 | 0.73 / 197 |
| chematic-compact10-distance | seed | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |
| chematic-compact10-distance | energy | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |
| chematic-compact10-distance | eprune0.5 | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |
| chematic-compact10-distance | eprune1.0 | 1.31 / 107 | 0.89 / 176 | 0.85 / 193 | 0.81 / 210 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 152, second better 0, within 0.01 Å 106
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 162, second better 27, within 0.01 Å 26
- rdkit-v3 vs rdkit-v3-prune10: first better 163, second better 0, within 0.01 Å 99
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 61, second better 70, within 0.01 Å 50
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 72, second better 49, within 0.01 Å 125
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 98, second better 67, within 0.01 Å 30
- chematic vs rdkit-v3: first better 0, second better 0, within 0.01 Å 299
- chematic vs rdkit-v3-postmin10: first better 152, second better 0, within 0.01 Å 106
- chematic vs rdkit-v3-postmin10-distance: first better 162, second better 27, within 0.01 Å 26
- chematic vs rdkit-v3-prune10: first better 163, second better 0, within 0.01 Å 99
- chematic vs chematic-compact10-distance: first better 162, second better 27, within 0.01 Å 26
- chematic-compact10-distance vs rdkit-v3: first better 27, second better 162, within 0.01 Å 26
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 70, second better 61, within 0.01 Å 50
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 299
- chematic-compact10-distance vs rdkit-v3-prune10: first better 98, second better 67, within 0.01 Å 30
