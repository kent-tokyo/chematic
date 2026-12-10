Molecules: 300; scored in every arm: 300; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic-compact10-distance | chematic-compact10-distance-basin |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 |
| Short ensembles | 1 | 143 | 300 | 134 | 300 | 300 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.57 / 74 / 196 | 1.51 / 87 / 201 | 1.47 / 93 / 213 | 1.50 / 83 / 201 | not available | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.09 / 128 / 249 | 1.03 / 142 / 261 | 1.00 / 150 / 256 | 1.05 / 142 / 262 | not available | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.99 / 152 / 259 | 0.99 / 153 / 272 | 0.95 / 159 / 268 | 0.94 / 162 / 273 | not available | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.80 / 194 / 281 | 0.99 / 153 / 272 | 0.95 / 159 / 268 | 0.94 / 162 / 273 | not available | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.54 / 85 / 198 | 1.47 / 85 / 203 | 1.47 / 95 / 210 | 1.47 / 88 / 207 | 1.47 / 95 / 210 | 1.55 / 93 / 201 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 1.14 / 133 / 252 | 0.97 / 154 / 257 | 0.96 / 158 / 263 | 1.04 / 144 / 256 | 0.96 / 158 / 263 | 0.96 / 158 / 262 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.94 / 158 / 267 | 0.93 / 167 / 272 | 0.91 / 174 / 277 | 0.91 / 162 / 273 | 0.91 / 174 / 277 | 0.91 / 174 / 277 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.71 / 195 / 289 | 0.93 / 167 / 272 | 0.91 / 174 / 277 | 0.91 / 162 / 273 | 0.91 / 174 / 277 | 0.91 / 174 / 277 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.47 / 85 | 1.47 / 85 | 1.47 / 95 | 1.47 / 88 | 1.47 / 95 | 1.47 / 95 |
| Conformers kept at 0.5 Å (median) | 38.0 | 10.0 | 10.0 | 9.0 | 10.0 | 10.0 |
| Returned conformers with status 0 | 95.5% | 99.4% | 99.3% | 99.3% | 99.3% | 99.3% |
| Embed s/molecule median (p90) | 0.859 (3.742) | 0.838 (3.659) | 0.868 (3.655) | 0.833 (3.674) | 1.828 (7.750) | 1.877 (7.552) |
| Optimization s/molecule median (p90) | 1.482 (6.765) | 1.524 (6.521) | 1.455 (6.560) | 0.341 (4.765) | 0.000 (0.000) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.54 / 85 | 1.26 / 115 | 1.14 / 133 | 0.94 / 158 |
| rdkit-v3 | energy | 1.47 / 85 | 1.28 / 106 | 1.20 / 122 | 1.03 / 146 |
| rdkit-v3 | eprune0.5 | 1.47 / 85 | 1.26 / 120 | 1.06 / 140 | 0.87 / 162 |
| rdkit-v3 | eprune1.0 | 1.47 / 85 | 1.11 / 137 | 1.03 / 148 | 0.84 / 169 |
| rdkit-v3-postmin10 | seed | 1.47 / 85 | 1.08 / 140 | 0.97 / 154 | 0.93 / 167 |
| rdkit-v3-postmin10 | energy | 1.47 / 85 | 1.08 / 140 | 0.97 / 154 | 0.93 / 167 |
| rdkit-v3-postmin10 | eprune0.5 | 1.47 / 85 | 1.08 / 140 | 0.97 / 154 | 0.93 / 167 |
| rdkit-v3-postmin10 | eprune1.0 | 1.47 / 85 | 1.08 / 140 | 0.97 / 154 | 0.93 / 167 |
| rdkit-v3-postmin10-distance | seed | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| rdkit-v3-postmin10-distance | energy | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| rdkit-v3-prune10 | seed | 1.47 / 88 | 1.16 / 124 | 1.04 / 144 | 0.91 / 162 |
| rdkit-v3-prune10 | energy | 1.47 / 88 | 1.16 / 124 | 1.04 / 144 | 0.91 / 162 |
| rdkit-v3-prune10 | eprune0.5 | 1.47 / 88 | 1.16 / 125 | 1.04 / 144 | 0.91 / 162 |
| rdkit-v3-prune10 | eprune1.0 | 1.47 / 88 | 1.11 / 131 | 1.03 / 146 | 0.91 / 162 |
| chematic-compact10-distance | seed | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| chematic-compact10-distance | energy | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| chematic-compact10-distance | eprune0.5 | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| chematic-compact10-distance | eprune1.0 | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| chematic-compact10-distance-basin | seed | 1.55 / 93 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| chematic-compact10-distance-basin | energy | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| chematic-compact10-distance-basin | eprune0.5 | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |
| chematic-compact10-distance-basin | eprune1.0 | 1.47 / 95 | 1.06 / 142 | 0.96 / 158 | 0.91 / 174 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 143, second better 0, within 0.01 Å 105
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 150, second better 18, within 0.01 Å 40
- rdkit-v3 vs rdkit-v3-prune10: first better 167, second better 0, within 0.01 Å 90
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 64, second better 82, within 0.01 Å 52
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 71, second better 44, within 0.01 Å 133
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 113, second better 68, within 0.01 Å 30
- chematic-compact10-distance vs rdkit-v3: first better 18, second better 150, within 0.01 Å 40
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 82, second better 64, within 0.01 Å 52
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance vs rdkit-v3-prune10: first better 113, second better 68, within 0.01 Å 30
- chematic-compact10-distance vs chematic-compact10-distance-basin: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance-basin vs rdkit-v3: first better 18, second better 150, within 0.01 Å 40
- chematic-compact10-distance-basin vs rdkit-v3-postmin10: first better 82, second better 64, within 0.01 Å 52
- chematic-compact10-distance-basin vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance-basin vs rdkit-v3-prune10: first better 113, second better 68, within 0.01 Å 30
