Molecules: 300; scored in every arm: 299; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic | chematic-compact10-distance |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 299, timeout 1 | error 1, ok 299 | embedding_failed 1, ok 299 | ok 299, timeout 1 | embedding_failed 1, ok 299 | embedding_failed 1, ok 299 |
| Short ensembles | 1 | 189 | 299 | 172 | 1 | 299 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.40 / 102 / 214 | 1.29 / 109 / 231 | 1.24 / 117 / 234 | 1.34 / 103 / 225 | 1.40 / 102 / 214 | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 0.96 / 156 / 262 | 0.94 / 164 / 267 | 0.89 / 173 / 270 | 0.88 / 168 / 263 | 0.96 / 156 / 262 | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.78 / 178 / 269 | 0.86 / 177 / 273 | 0.86 / 181 / 279 | 0.83 / 187 / 272 | 0.78 / 178 / 269 | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.59 / 217 / 290 | 0.86 / 177 / 273 | 0.86 / 181 / 279 | 0.83 / 187 / 272 | 0.59 / 217 / 290 | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.38 / 109 / 218 | 1.23 / 118 / 236 | 1.20 / 120 / 237 | 1.28 / 108 / 225 | 1.38 / 109 / 218 | 1.20 / 120 / 237 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 0.94 / 159 / 270 | 0.84 / 183 / 271 | 0.82 / 190 / 275 | 0.84 / 177 / 271 | 0.94 / 159 / 270 | 0.82 / 190 / 275 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.81 / 175 / 282 | 0.80 / 206 / 282 | 0.78 / 203 / 285 | 0.81 / 192 / 284 | 0.81 / 175 / 282 | 0.78 / 203 / 285 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.60 / 226 / 292 | 0.80 / 206 / 282 | 0.78 / 203 / 285 | 0.81 / 192 / 284 | 0.60 / 226 / 292 | 0.78 / 203 / 285 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.23 / 119 | 1.23 / 118 | 1.20 / 120 | 1.28 / 108 | 1.23 / 119 | 1.20 / 120 |
| Conformers kept at 0.5 Å (median) | 28 | 6 | 6 | 6 | 28 | 6 |
| Returned conformers with status 0 | 97.4% | 99.0% | 99.0% | 99.0% | 97.4% | 99.0% |
| Embed s/molecule median (p90) | 0.712 (2.767) | 0.737 (2.819) | 0.723 (2.755) | 0.746 (2.824) | 0.626 (2.494) | 1.490 (5.621) |
| Optimization s/molecule median (p90) | 1.230 (4.760) | 1.218 (4.833) | 1.228 (4.586) | 0.169 (3.293) | 0.884 (3.259) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.38 / 109 | 1.07 / 144 | 0.94 / 159 | 0.81 / 175 |
| rdkit-v3 | energy | 1.23 / 119 | 1.01 / 147 | 0.95 / 159 | 0.84 / 176 |
| rdkit-v3 | eprune0.5 | 1.23 / 119 | 0.95 / 159 | 0.86 / 173 | 0.73 / 194 |
| rdkit-v3 | eprune1.0 | 1.23 / 119 | 0.92 / 162 | 0.83 / 177 | 0.73 / 207 |
| rdkit-v3-postmin10 | seed | 1.23 / 118 | 0.89 / 168 | 0.84 / 183 | 0.80 / 206 |
| rdkit-v3-postmin10 | energy | 1.23 / 118 | 0.89 / 168 | 0.84 / 183 | 0.80 / 206 |
| rdkit-v3-postmin10 | eprune0.5 | 1.23 / 118 | 0.89 / 168 | 0.84 / 183 | 0.80 / 206 |
| rdkit-v3-postmin10 | eprune1.0 | 1.23 / 118 | 0.89 / 168 | 0.84 / 183 | 0.80 / 206 |
| rdkit-v3-postmin10-distance | seed | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |
| rdkit-v3-postmin10-distance | energy | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |
| rdkit-v3-prune10 | seed | 1.28 / 108 | 0.95 / 158 | 0.84 / 177 | 0.81 / 192 |
| rdkit-v3-prune10 | energy | 1.28 / 108 | 0.95 / 158 | 0.84 / 177 | 0.81 / 192 |
| rdkit-v3-prune10 | eprune0.5 | 1.28 / 108 | 0.93 / 159 | 0.84 / 177 | 0.81 / 192 |
| rdkit-v3-prune10 | eprune1.0 | 1.28 / 108 | 0.90 / 164 | 0.84 / 179 | 0.81 / 192 |
| chematic | seed | 1.38 / 109 | 1.07 / 144 | 0.94 / 159 | 0.81 / 175 |
| chematic | energy | 1.23 / 119 | 1.01 / 147 | 0.95 / 159 | 0.84 / 176 |
| chematic | eprune0.5 | 1.23 / 119 | 0.95 / 159 | 0.86 / 173 | 0.73 / 194 |
| chematic | eprune1.0 | 1.23 / 119 | 0.92 / 162 | 0.83 / 177 | 0.73 / 207 |
| chematic-compact10-distance | seed | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |
| chematic-compact10-distance | energy | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |
| chematic-compact10-distance | eprune0.5 | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |
| chematic-compact10-distance | eprune1.0 | 1.20 / 120 | 0.88 / 174 | 0.82 / 190 | 0.78 / 203 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 146, second better 0, within 0.01 Å 109
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 152, second better 29, within 0.01 Å 32
- rdkit-v3 vs rdkit-v3-prune10: first better 165, second better 0, within 0.01 Å 105
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 62, second better 80, within 0.01 Å 56
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 69, second better 55, within 0.01 Å 121
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 106, second better 65, within 0.01 Å 34
- chematic vs rdkit-v3: first better 0, second better 0, within 0.01 Å 299
- chematic vs rdkit-v3-postmin10: first better 146, second better 0, within 0.01 Å 109
- chematic vs rdkit-v3-postmin10-distance: first better 152, second better 29, within 0.01 Å 32
- chematic vs rdkit-v3-prune10: first better 165, second better 0, within 0.01 Å 105
- chematic vs chematic-compact10-distance: first better 152, second better 29, within 0.01 Å 32
- chematic-compact10-distance vs rdkit-v3: first better 29, second better 152, within 0.01 Å 32
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 80, second better 62, within 0.01 Å 56
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 299
- chematic-compact10-distance vs rdkit-v3-prune10: first better 106, second better 65, within 0.01 Å 34
