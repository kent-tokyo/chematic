Molecules: 300; scored in every arm: 300; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic-compact10 | chematic-compact10-distance |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 |
| Short ensembles | 0 | 142 | 300 | 132 | 142 | 300 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.66 / 70 / 189 | 1.56 / 79 / 197 | 1.61 / 79 / 197 | 1.54 / 80 / 193 | not available | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.20 / 123 / 246 | 1.03 / 143 / 252 | 1.03 / 142 / 252 | 1.07 / 140 / 255 | not available | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 1.04 / 145 / 260 | 0.98 / 154 / 268 | 0.98 / 154 / 264 | 0.95 / 156 / 270 | not available | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.76 / 191 / 281 | 0.98 / 154 / 268 | 0.98 / 154 / 264 | 0.95 / 156 / 270 | not available | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.68 / 71 / 183 | 1.61 / 84 / 195 | 1.62 / 79 / 189 | 1.64 / 87 / 191 | 1.61 / 84 / 195 | 1.62 / 79 / 189 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 1.14 / 130 / 251 | 1.00 / 149 / 259 | 0.95 / 155 / 250 | 1.05 / 143 / 257 | 1.00 / 149 / 259 | 0.95 / 155 / 250 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.99 / 151 / 266 | 0.92 / 170 / 271 | 0.89 / 171 / 269 | 0.94 / 161 / 269 | 0.92 / 170 / 271 | 0.89 / 171 / 269 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.77 / 198 / 287 | 0.92 / 170 / 271 | 0.89 / 171 / 269 | 0.94 / 161 / 269 | 0.92 / 170 / 271 | 0.89 / 171 / 269 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.61 / 84 | 1.61 / 84 | 1.62 / 79 | 1.64 / 87 | 1.61 / 84 | 1.62 / 79 |
| Conformers kept at 0.5 Å (median) | 39.0 | 10.0 | 10.0 | 9.0 | 10.0 | 10.0 |
| Returned conformers with status 0 | 95.4% | 99.1% | 99.0% | 99.1% | 99.1% | 99.0% |
| Embed s/molecule median (p90) | 1.188 (4.762) | 1.150 (4.685) | 1.154 (4.647) | 1.174 (4.761) | 2.631 (10.020) | 2.552 (9.528) |
| Optimization s/molecule median (p90) | 2.091 (7.690) | 2.137 (7.863) | 2.065 (7.219) | 0.472 (6.655) | 0.000 (0.000) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.68 / 71 | 1.38 / 107 | 1.14 / 130 | 0.99 / 151 |
| rdkit-v3 | energy | 1.61 / 84 | 1.39 / 99 | 1.26 / 114 | 1.05 / 141 |
| rdkit-v3 | eprune0.5 | 1.61 / 84 | 1.31 / 113 | 1.15 / 134 | 0.90 / 163 |
| rdkit-v3 | eprune1.0 | 1.61 / 84 | 1.25 / 122 | 1.01 / 146 | 0.89 / 170 |
| rdkit-v3-postmin10 | seed | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| rdkit-v3-postmin10 | energy | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| rdkit-v3-postmin10 | eprune0.5 | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| rdkit-v3-postmin10 | eprune1.0 | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| rdkit-v3-postmin10-distance | seed | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |
| rdkit-v3-postmin10-distance | energy | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |
| rdkit-v3-prune10 | seed | 1.64 / 87 | 1.16 / 128 | 1.05 / 143 | 0.94 / 161 |
| rdkit-v3-prune10 | energy | 1.64 / 87 | 1.16 / 128 | 1.05 / 143 | 0.94 / 161 |
| rdkit-v3-prune10 | eprune0.5 | 1.64 / 87 | 1.15 / 130 | 1.04 / 144 | 0.94 / 161 |
| rdkit-v3-prune10 | eprune1.0 | 1.64 / 87 | 1.13 / 133 | 1.04 / 144 | 0.94 / 161 |
| chematic-compact10 | seed | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| chematic-compact10 | energy | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| chematic-compact10 | eprune0.5 | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| chematic-compact10 | eprune1.0 | 1.61 / 84 | 1.14 / 132 | 1.00 / 149 | 0.92 / 170 |
| chematic-compact10-distance | seed | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |
| chematic-compact10-distance | energy | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |
| chematic-compact10-distance | eprune0.5 | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |
| chematic-compact10-distance | eprune1.0 | 1.62 / 79 | 1.13 / 136 | 0.95 / 155 | 0.89 / 171 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 155, second better 0, within 0.01 Å 103
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 161, second better 27, within 0.01 Å 34
- rdkit-v3 vs rdkit-v3-prune10: first better 143, second better 0, within 0.01 Å 109
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 58, second better 84, within 0.01 Å 54
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 55, second better 47, within 0.01 Å 156
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 95, second better 67, within 0.01 Å 36
- chematic-compact10 vs rdkit-v3: first better 0, second better 155, within 0.01 Å 103
- chematic-compact10 vs rdkit-v3-postmin10: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10 vs rdkit-v3-postmin10-distance: first better 58, second better 84, within 0.01 Å 54
- chematic-compact10 vs rdkit-v3-prune10: first better 55, second better 47, within 0.01 Å 156
- chematic-compact10 vs chematic-compact10-distance: first better 58, second better 84, within 0.01 Å 54
- chematic-compact10-distance vs rdkit-v3: first better 27, second better 161, within 0.01 Å 34
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 84, second better 58, within 0.01 Å 54
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance vs rdkit-v3-prune10: first better 95, second better 67, within 0.01 Å 36
