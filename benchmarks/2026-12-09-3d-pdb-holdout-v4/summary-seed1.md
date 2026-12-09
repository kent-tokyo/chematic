Molecules: 300; scored in every arm: 300; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic-compact10 | chematic-compact10-distance |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 |
| Short ensembles | 0 | 142 | 300 | 132 | 142 | 300 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.73 / 65 / 181 | 1.65 / 81 / 194 | 1.54 / 82 / 197 | 1.57 / 78 / 195 | not available | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.18 / 132 / 245 | 1.03 / 146 / 247 | 1.03 / 146 / 252 | 1.05 / 144 / 250 | not available | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.97 / 156 / 260 | 0.98 / 154 / 267 | 0.99 / 154 / 272 | 0.93 / 169 / 269 | not available | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.74 / 191 / 281 | 0.98 / 154 / 267 | 0.99 / 154 / 272 | 0.93 / 169 / 269 | not available | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.81 / 68 / 179 | 1.61 / 77 / 190 | 1.58 / 85 / 193 | 1.59 / 84 / 189 | 1.61 / 77 / 190 | 1.58 / 85 / 193 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 1.14 / 133 / 242 | 1.00 / 149 / 251 | 0.93 / 161 / 255 | 1.04 / 146 / 249 | 1.00 / 149 / 251 | 0.93 / 161 / 255 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.94 / 156 / 268 | 0.93 / 161 / 270 | 0.88 / 172 / 275 | 0.89 / 168 / 269 | 0.93 / 161 / 270 | 0.88 / 172 / 275 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.71 / 196 / 291 | 0.93 / 161 / 270 | 0.88 / 172 / 275 | 0.89 / 168 / 269 | 0.93 / 161 / 270 | 0.88 / 172 / 275 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.61 / 76 | 1.61 / 77 | 1.58 / 85 | 1.59 / 83 | 1.61 / 77 | 1.58 / 85 |
| Conformers kept at 0.5 Å (median) | 39.0 | 10.0 | 10.0 | 9.0 | 10.0 | 10.0 |
| Returned conformers with status 0 | 95.5% | 99.1% | 99.0% | 99.1% | 99.1% | 99.0% |
| Embed s/molecule median (p90) | 1.007 (3.967) | 1.007 (3.912) | 1.011 (3.884) | 1.005 (3.956) | 2.145 (7.753) | 2.082 (7.715) |
| Optimization s/molecule median (p90) | 1.696 (6.575) | 1.666 (6.399) | 1.710 (6.034) | 0.379 (5.107) | 0.000 (0.000) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.81 / 68 | 1.33 / 107 | 1.14 / 133 | 0.94 / 156 |
| rdkit-v3 | energy | 1.61 / 76 | 1.36 / 104 | 1.23 / 117 | 1.07 / 140 |
| rdkit-v3 | eprune0.5 | 1.61 / 76 | 1.26 / 119 | 1.13 / 133 | 0.92 / 161 |
| rdkit-v3 | eprune1.0 | 1.61 / 76 | 1.20 / 124 | 1.05 / 143 | 0.90 / 165 |
| rdkit-v3-postmin10 | seed | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| rdkit-v3-postmin10 | energy | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| rdkit-v3-postmin10 | eprune0.5 | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| rdkit-v3-postmin10 | eprune1.0 | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| rdkit-v3-postmin10-distance | seed | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |
| rdkit-v3-postmin10-distance | energy | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |
| rdkit-v3-prune10 | seed | 1.59 / 84 | 1.23 / 131 | 1.04 / 146 | 0.89 / 168 |
| rdkit-v3-prune10 | energy | 1.59 / 83 | 1.23 / 131 | 1.04 / 146 | 0.89 / 168 |
| rdkit-v3-prune10 | eprune0.5 | 1.59 / 83 | 1.23 / 131 | 1.01 / 148 | 0.89 / 168 |
| rdkit-v3-prune10 | eprune1.0 | 1.59 / 83 | 1.22 / 132 | 1.01 / 148 | 0.89 / 168 |
| chematic-compact10 | seed | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| chematic-compact10 | energy | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| chematic-compact10 | eprune0.5 | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| chematic-compact10 | eprune1.0 | 1.61 / 77 | 1.09 / 132 | 1.00 / 149 | 0.93 / 161 |
| chematic-compact10-distance | seed | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |
| chematic-compact10-distance | energy | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |
| chematic-compact10-distance | eprune0.5 | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |
| chematic-compact10-distance | eprune1.0 | 1.58 / 85 | 1.09 / 140 | 0.93 / 161 | 0.88 / 172 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 148, second better 0, within 0.01 Å 110
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 146, second better 31, within 0.01 Å 31
- rdkit-v3 vs rdkit-v3-prune10: first better 151, second better 0, within 0.01 Å 116
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 53, second better 89, within 0.01 Å 50
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 51, second better 49, within 0.01 Å 143
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 103, second better 72, within 0.01 Å 36
- chematic-compact10 vs rdkit-v3: first better 0, second better 148, within 0.01 Å 110
- chematic-compact10 vs rdkit-v3-postmin10: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10 vs rdkit-v3-postmin10-distance: first better 53, second better 89, within 0.01 Å 50
- chematic-compact10 vs rdkit-v3-prune10: first better 51, second better 49, within 0.01 Å 143
- chematic-compact10 vs chematic-compact10-distance: first better 53, second better 89, within 0.01 Å 50
- chematic-compact10-distance vs rdkit-v3: first better 31, second better 146, within 0.01 Å 31
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 89, second better 53, within 0.01 Å 50
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance vs rdkit-v3-prune10: first better 103, second better 72, within 0.01 Å 36
