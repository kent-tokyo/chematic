Molecules: 300; scored in every arm: 300; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic-compact10-distance | chematic-compact10-distance-basin |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 |
| Short ensembles | 1 | 142 | 300 | 129 | 300 | 300 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.64 / 77 / 194 | 1.53 / 94 / 199 | 1.47 / 84 / 207 | 1.59 / 82 / 204 | not available | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.16 / 129 / 247 | 1.05 / 145 / 262 | 1.03 / 142 / 256 | 1.08 / 137 / 262 | not available | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 0.99 / 150 / 263 | 0.95 / 157 / 270 | 0.98 / 156 / 269 | 0.99 / 152 / 270 | not available | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.79 / 186 / 279 | 0.95 / 157 / 270 | 0.98 / 156 / 269 | 0.99 / 152 / 270 | not available | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.64 / 86 / 196 | 1.54 / 89 / 193 | 1.46 / 92 / 215 | 1.54 / 93 / 199 | 1.46 / 92 / 215 | 1.45 / 96 / 215 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 1.06 / 142 / 255 | 0.97 / 158 / 256 | 0.96 / 161 / 256 | 1.01 / 148 / 257 | 0.96 / 161 / 256 | 0.96 / 161 / 256 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.94 / 165 / 270 | 0.93 / 171 / 269 | 0.89 / 177 / 271 | 0.91 / 169 / 266 | 0.89 / 177 / 271 | 0.89 / 177 / 271 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.71 / 196 / 289 | 0.93 / 171 / 269 | 0.89 / 177 / 271 | 0.91 / 169 / 266 | 0.89 / 177 / 271 | 0.89 / 177 / 271 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.54 / 89 | 1.54 / 89 | 1.46 / 92 | 1.54 / 93 | 1.46 / 92 | 1.46 / 92 |
| Conformers kept at 0.5 Å (median) | 37.5 | 10.0 | 10.0 | 9.5 | 10.0 | 10.0 |
| Returned conformers with status 0 | 95.4% | 99.6% | 99.3% | 99.6% | 99.3% | 99.3% |
| Embed s/molecule median (p90) | 0.853 (3.657) | 0.864 (3.481) | 0.858 (3.472) | 0.852 (3.582) | 1.835 (7.656) | 1.836 (7.411) |
| Optimization s/molecule median (p90) | 1.554 (6.299) | 1.553 (6.388) | 1.488 (6.099) | 0.376 (4.588) | 0.000 (0.000) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.64 / 86 | 1.24 / 125 | 1.06 / 142 | 0.94 / 165 |
| rdkit-v3 | energy | 1.54 / 89 | 1.27 / 116 | 1.16 / 127 | 1.02 / 148 |
| rdkit-v3 | eprune0.5 | 1.54 / 89 | 1.21 / 127 | 1.07 / 142 | 0.83 / 163 |
| rdkit-v3 | eprune1.0 | 1.54 / 89 | 1.12 / 134 | 1.00 / 150 | 0.84 / 169 |
| rdkit-v3-postmin10 | seed | 1.54 / 89 | 1.06 / 141 | 0.97 / 158 | 0.93 / 171 |
| rdkit-v3-postmin10 | energy | 1.54 / 89 | 1.06 / 141 | 0.97 / 158 | 0.93 / 171 |
| rdkit-v3-postmin10 | eprune0.5 | 1.54 / 89 | 1.06 / 141 | 0.97 / 158 | 0.93 / 171 |
| rdkit-v3-postmin10 | eprune1.0 | 1.54 / 89 | 1.06 / 141 | 0.97 / 158 | 0.93 / 171 |
| rdkit-v3-postmin10-distance | seed | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| rdkit-v3-postmin10-distance | energy | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| rdkit-v3-prune10 | seed | 1.54 / 93 | 1.11 / 134 | 1.01 / 148 | 0.91 / 169 |
| rdkit-v3-prune10 | energy | 1.54 / 93 | 1.11 / 134 | 1.01 / 148 | 0.91 / 169 |
| rdkit-v3-prune10 | eprune0.5 | 1.54 / 93 | 1.11 / 135 | 1.01 / 148 | 0.91 / 169 |
| rdkit-v3-prune10 | eprune1.0 | 1.54 / 93 | 1.11 / 138 | 0.99 / 153 | 0.91 / 169 |
| chematic-compact10-distance | seed | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| chematic-compact10-distance | energy | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| chematic-compact10-distance | eprune0.5 | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| chematic-compact10-distance | eprune1.0 | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| chematic-compact10-distance-basin | seed | 1.45 / 96 | 1.03 / 147 | 0.96 / 161 | 0.89 / 177 |
| chematic-compact10-distance-basin | energy | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| chematic-compact10-distance-basin | eprune0.5 | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |
| chematic-compact10-distance-basin | eprune1.0 | 1.46 / 92 | 1.04 / 146 | 0.96 / 161 | 0.89 / 177 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 141, second better 0, within 0.01 Å 103
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 157, second better 18, within 0.01 Å 27
- rdkit-v3 vs rdkit-v3-prune10: first better 164, second better 0, within 0.01 Å 89
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 68, second better 75, within 0.01 Å 45
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 66, second better 48, within 0.01 Å 138
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 97, second better 60, within 0.01 Å 38
- chematic-compact10-distance vs rdkit-v3: first better 18, second better 157, within 0.01 Å 27
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 75, second better 68, within 0.01 Å 45
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance vs rdkit-v3-prune10: first better 97, second better 60, within 0.01 Å 38
- chematic-compact10-distance vs chematic-compact10-distance-basin: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance-basin vs rdkit-v3: first better 18, second better 157, within 0.01 Å 27
- chematic-compact10-distance-basin vs rdkit-v3-postmin10: first better 75, second better 68, within 0.01 Å 45
- chematic-compact10-distance-basin vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance-basin vs rdkit-v3-prune10: first better 97, second better 60, within 0.01 Å 38
