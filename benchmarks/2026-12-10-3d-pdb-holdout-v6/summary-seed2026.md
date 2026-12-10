Molecules: 300; scored in every arm: 300; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic-compact10-distance | chematic-compact10-distance-basin |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 |
| Short ensembles | 1 | 142 | 300 | 137 | 300 | 300 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.59 / 76 / 192 | 1.54 / 84 / 204 | 1.47 / 88 / 212 | 1.56 / 77 / 198 | not available | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.17 / 128 / 247 | 1.08 / 137 / 255 | 1.03 / 146 / 254 | 1.07 / 134 / 259 | not available | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 1.01 / 149 / 263 | 1.02 / 146 / 267 | 0.96 / 158 / 268 | 0.97 / 155 / 271 | not available | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.74 / 191 / 283 | 1.02 / 146 / 267 | 0.96 / 158 / 268 | 0.97 / 155 / 271 | not available | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.56 / 80 / 188 | 1.54 / 83 / 202 | 1.37 / 95 / 213 | 1.59 / 81 / 201 | 1.37 / 95 / 213 | 1.37 / 101 / 208 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 1.10 / 134 / 250 | 0.98 / 153 / 258 | 0.96 / 160 / 259 | 1.01 / 149 / 260 | 0.96 / 160 / 259 | 0.96 / 160 / 258 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.99 / 155 / 266 | 0.94 / 166 / 270 | 0.91 / 169 / 273 | 0.96 / 162 / 269 | 0.91 / 169 / 273 | 0.91 / 169 / 273 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.71 / 197 / 286 | 0.94 / 166 / 270 | 0.91 / 169 / 273 | 0.96 / 162 / 269 | 0.91 / 169 / 273 | 0.91 / 169 / 273 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.54 / 83 | 1.54 / 83 | 1.37 / 95 | 1.59 / 81 | 1.37 / 95 | 1.37 / 95 |
| Conformers kept at 0.5 Å (median) | 38.0 | 10.0 | 10.0 | 9.0 | 10.0 | 10.0 |
| Returned conformers with status 0 | 95.8% | 99.6% | 99.5% | 99.6% | 99.5% | 99.5% |
| Embed s/molecule median (p90) | 0.881 (3.723) | 0.904 (3.683) | 0.884 (3.684) | 0.895 (3.796) | 1.882 (7.592) | 1.930 (7.801) |
| Optimization s/molecule median (p90) | 1.624 (6.818) | 1.645 (6.839) | 1.660 (6.578) | 0.377 (5.422) | 0.000 (0.000) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.56 / 80 | 1.21 / 115 | 1.10 / 134 | 0.99 / 155 |
| rdkit-v3 | energy | 1.54 / 83 | 1.28 / 112 | 1.14 / 130 | 1.05 / 144 |
| rdkit-v3 | eprune0.5 | 1.54 / 83 | 1.18 / 128 | 1.06 / 144 | 0.90 / 162 |
| rdkit-v3 | eprune1.0 | 1.54 / 83 | 1.12 / 136 | 0.97 / 151 | 0.86 / 166 |
| rdkit-v3-postmin10 | seed | 1.54 / 83 | 1.05 / 144 | 0.98 / 153 | 0.94 / 166 |
| rdkit-v3-postmin10 | energy | 1.54 / 83 | 1.05 / 144 | 0.98 / 153 | 0.94 / 166 |
| rdkit-v3-postmin10 | eprune0.5 | 1.54 / 83 | 1.05 / 144 | 0.98 / 153 | 0.94 / 166 |
| rdkit-v3-postmin10 | eprune1.0 | 1.54 / 83 | 1.05 / 144 | 0.98 / 153 | 0.94 / 166 |
| rdkit-v3-postmin10-distance | seed | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| rdkit-v3-postmin10-distance | energy | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| rdkit-v3-prune10 | seed | 1.59 / 81 | 1.09 / 135 | 1.01 / 149 | 0.96 / 162 |
| rdkit-v3-prune10 | energy | 1.59 / 81 | 1.09 / 135 | 1.01 / 149 | 0.96 / 162 |
| rdkit-v3-prune10 | eprune0.5 | 1.59 / 81 | 1.09 / 135 | 1.01 / 149 | 0.96 / 162 |
| rdkit-v3-prune10 | eprune1.0 | 1.59 / 81 | 1.07 / 135 | 1.00 / 150 | 0.96 / 162 |
| chematic-compact10-distance | seed | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| chematic-compact10-distance | energy | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| chematic-compact10-distance | eprune0.5 | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| chematic-compact10-distance | eprune1.0 | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| chematic-compact10-distance-basin | seed | 1.37 / 101 | 1.01 / 149 | 0.96 / 160 | 0.91 / 169 |
| chematic-compact10-distance-basin | energy | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| chematic-compact10-distance-basin | eprune0.5 | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |
| chematic-compact10-distance-basin | eprune1.0 | 1.37 / 95 | 1.04 / 146 | 0.96 / 160 | 0.91 / 169 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 150, second better 0, within 0.01 Å 102
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 152, second better 13, within 0.01 Å 25
- rdkit-v3 vs rdkit-v3-prune10: first better 163, second better 0, within 0.01 Å 94
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 58, second better 72, within 0.01 Å 51
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 67, second better 46, within 0.01 Å 137
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 98, second better 65, within 0.01 Å 31
- chematic-compact10-distance vs rdkit-v3: first better 13, second better 152, within 0.01 Å 25
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 72, second better 58, within 0.01 Å 51
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance vs rdkit-v3-prune10: first better 98, second better 65, within 0.01 Å 31
- chematic-compact10-distance vs chematic-compact10-distance-basin: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance-basin vs rdkit-v3: first better 13, second better 152, within 0.01 Å 25
- chematic-compact10-distance-basin vs rdkit-v3-postmin10: first better 72, second better 58, within 0.01 Å 51
- chematic-compact10-distance-basin vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance-basin vs rdkit-v3-prune10: first better 98, second better 65, within 0.01 Å 31
