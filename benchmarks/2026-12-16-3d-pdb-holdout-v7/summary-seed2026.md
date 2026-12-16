Molecules: 300; scored in every arm: 299; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic | chematic-compact10-distance |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 299, timeout 1 | error 1, ok 299 | embedding_failed 1, ok 299 | ok 299, timeout 1 | embedding_failed 1, ok 299 | embedding_failed 1, ok 299 |
| Short ensembles | 1 | 187 | 299 | 173 | 1 | 299 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.32 / 103 / 229 | 1.29 / 107 / 231 | 1.19 / 114 / 236 | 1.33 / 108 / 230 | 1.32 / 103 / 229 | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 0.89 / 165 / 263 | 0.91 / 176 / 274 | 0.91 / 168 / 271 | 0.87 / 173 / 273 | 0.89 / 165 / 263 | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.80 / 186 / 270 | 0.87 / 189 / 278 | 0.87 / 179 / 280 | 0.80 / 197 / 279 | 0.80 / 186 / 270 | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.60 / 229 / 288 | 0.87 / 189 / 278 | 0.87 / 179 / 280 | 0.80 / 197 / 279 | 0.60 / 229 / 288 | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.30 / 107 / 230 | 1.31 / 113 / 230 | 1.16 / 126 / 244 | 1.26 / 116 / 230 | 1.30 / 107 / 230 | 1.16 / 126 / 244 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 0.95 / 162 / 266 | 0.83 / 189 / 273 | 0.83 / 190 / 277 | 0.88 / 175 / 272 | 0.95 / 162 / 266 | 0.83 / 190 / 277 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.83 / 183 / 274 | 0.82 / 202 / 282 | 0.80 / 199 / 285 | 0.84 / 192 / 277 | 0.83 / 183 / 274 | 0.80 / 199 / 285 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.62 / 222 / 292 | 0.82 / 202 / 282 | 0.80 / 199 / 285 | 0.84 / 192 / 277 | 0.62 / 222 / 292 | 0.80 / 199 / 285 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.27 / 113 | 1.31 / 113 | 1.16 / 126 | 1.26 / 115 | 1.27 / 113 | 1.16 / 126 |
| Conformers kept at 0.5 Å (median) | 27 | 6 | 6 | 6 | 27 | 6 |
| Returned conformers with status 0 | 97.5% | 99.2% | 99.2% | 99.1% | 97.5% | 99.2% |
| Embed s/molecule median (p90) | 0.637 (3.197) | 0.664 (3.220) | 0.643 (3.151) | 0.627 (3.234) | 0.547 (2.615) | 1.371 (5.701) |
| Optimization s/molecule median (p90) | 1.219 (4.996) | 1.212 (4.864) | 1.211 (4.680) | 0.168 (3.684) | 0.846 (3.210) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.30 / 107 | 1.03 / 146 | 0.95 / 162 | 0.83 / 183 |
| rdkit-v3 | energy | 1.27 / 113 | 1.01 / 146 | 0.94 / 158 | 0.86 / 176 |
| rdkit-v3 | eprune0.5 | 1.27 / 113 | 0.95 / 156 | 0.86 / 171 | 0.77 / 187 |
| rdkit-v3 | eprune1.0 | 1.27 / 113 | 0.92 / 164 | 0.83 / 179 | 0.77 / 197 |
| rdkit-v3-postmin10 | seed | 1.31 / 113 | 0.87 / 172 | 0.83 / 189 | 0.82 / 202 |
| rdkit-v3-postmin10 | energy | 1.31 / 113 | 0.87 / 172 | 0.83 / 189 | 0.82 / 202 |
| rdkit-v3-postmin10 | eprune0.5 | 1.31 / 113 | 0.87 / 172 | 0.83 / 189 | 0.82 / 202 |
| rdkit-v3-postmin10 | eprune1.0 | 1.31 / 113 | 0.87 / 172 | 0.83 / 189 | 0.82 / 202 |
| rdkit-v3-postmin10-distance | seed | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |
| rdkit-v3-postmin10-distance | energy | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |
| rdkit-v3-prune10 | seed | 1.26 / 116 | 0.93 / 159 | 0.88 / 175 | 0.84 / 192 |
| rdkit-v3-prune10 | energy | 1.26 / 115 | 0.93 / 159 | 0.88 / 175 | 0.84 / 192 |
| rdkit-v3-prune10 | eprune0.5 | 1.26 / 115 | 0.93 / 159 | 0.88 / 175 | 0.84 / 192 |
| rdkit-v3-prune10 | eprune1.0 | 1.26 / 115 | 0.93 / 162 | 0.87 / 179 | 0.84 / 192 |
| chematic | seed | 1.30 / 107 | 1.03 / 146 | 0.95 / 162 | 0.83 / 183 |
| chematic | energy | 1.27 / 113 | 1.01 / 146 | 0.94 / 158 | 0.86 / 176 |
| chematic | eprune0.5 | 1.27 / 113 | 0.95 / 156 | 0.86 / 171 | 0.77 / 187 |
| chematic | eprune1.0 | 1.27 / 113 | 0.92 / 164 | 0.83 / 179 | 0.77 / 197 |
| chematic-compact10-distance | seed | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |
| chematic-compact10-distance | energy | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |
| chematic-compact10-distance | eprune0.5 | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |
| chematic-compact10-distance | eprune1.0 | 1.16 / 126 | 0.94 / 169 | 0.83 / 190 | 0.80 / 199 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 149, second better 0, within 0.01 Å 103
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 152, second better 28, within 0.01 Å 31
- rdkit-v3 vs rdkit-v3-prune10: first better 161, second better 0, within 0.01 Å 101
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 64, second better 81, within 0.01 Å 48
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 72, second better 48, within 0.01 Å 123
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 111, second better 68, within 0.01 Å 29
- chematic vs rdkit-v3: first better 0, second better 0, within 0.01 Å 299
- chematic vs rdkit-v3-postmin10: first better 149, second better 0, within 0.01 Å 103
- chematic vs rdkit-v3-postmin10-distance: first better 152, second better 28, within 0.01 Å 31
- chematic vs rdkit-v3-prune10: first better 161, second better 0, within 0.01 Å 101
- chematic vs chematic-compact10-distance: first better 152, second better 28, within 0.01 Å 31
- chematic-compact10-distance vs rdkit-v3: first better 28, second better 152, within 0.01 Å 31
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 81, second better 64, within 0.01 Å 48
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 299
- chematic-compact10-distance vs rdkit-v3-prune10: first better 111, second better 68, within 0.01 Å 29
