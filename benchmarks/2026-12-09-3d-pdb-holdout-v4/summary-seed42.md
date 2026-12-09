Molecules: 300; scored in every arm: 300; 50 conformers per arm.

| | rdkit-v3 | rdkit-v3-postmin10 | rdkit-v3-postmin10-distance | rdkit-v3-prune10 | chematic-compact10 | chematic-compact10-distance |
|---|---:|---:|---:|---:|---:|---:|
| Outcomes | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 | ok 300 |
| Short ensembles | 0 | 140 | 300 | 128 | 140 | 300 |
| Best of 1 (embedded): median Å / ≤1 Å / ≤2 Å | 1.69 / 64 / 178 | 1.62 / 81 / 195 | 1.64 / 77 / 197 | 1.58 / 78 / 201 | not available | not available |
| Best of 5 (embedded): median Å / ≤1 Å / ≤2 Å | 1.25 / 115 / 236 | 1.03 / 145 / 253 | 1.03 / 147 / 248 | 1.07 / 142 / 254 | not available | not available |
| Best of 10 (embedded): median Å / ≤1 Å / ≤2 Å | 1.01 / 147 / 257 | 0.98 / 155 / 263 | 0.96 / 156 / 263 | 0.95 / 162 / 264 | not available | not available |
| Best of 50 (embedded): median Å / ≤1 Å / ≤2 Å | 0.74 / 191 / 281 | 0.98 / 155 / 263 | 0.96 / 156 / 263 | 0.95 / 162 / 264 | not available | not available |
| Best of 1 (optimized): median Å / ≤1 Å / ≤2 Å | 1.73 / 71 / 184 | 1.73 / 79 / 183 | 1.63 / 80 / 195 | 1.58 / 83 / 190 | 1.73 / 79 / 183 | 1.63 / 80 / 195 |
| Best of 5 (optimized): median Å / ≤1 Å / ≤2 Å | 1.24 / 126 / 246 | 1.00 / 150 / 248 | 0.95 / 160 / 257 | 1.01 / 145 / 247 | 1.00 / 150 / 248 | 0.95 / 160 / 257 |
| Best of 10 (optimized): median Å / ≤1 Å / ≤2 Å | 0.99 / 151 / 265 | 0.91 / 169 / 266 | 0.88 / 175 / 273 | 0.93 / 164 / 262 | 0.91 / 169 / 266 | 0.88 / 175 / 273 |
| Best of 50 (optimized): median Å / ≤1 Å / ≤2 Å | 0.76 / 198 / 289 | 0.91 / 169 / 266 | 0.88 / 175 / 273 | 0.93 / 164 / 262 | 0.91 / 169 / 266 | 0.88 / 175 / 273 |
| Lowest-energy conformer: median Å / ≤1 Å | 1.74 / 79 | 1.73 / 79 | 1.63 / 80 | 1.58 / 83 | 1.73 / 79 | 1.63 / 80 |
| Conformers kept at 0.5 Å (median) | 39.0 | 10.0 | 10.0 | 9.0 | 10.0 | 10.0 |
| Returned conformers with status 0 | 95.7% | 99.1% | 99.0% | 99.1% | 99.1% | 99.0% |
| Embed s/molecule median (p90) | 1.298 (5.861) | 1.298 (5.539) | 1.326 (5.653) | 1.310 (5.730) | 2.905 (11.240) | 2.839 (10.823) |
| Optimization s/molecule median (p90) | 2.330 (8.703) | 2.284 (8.341) | 2.293 (8.137) | 0.529 (7.119) | 0.000 (0.000) | 0.000 (0.000) |

First k optimized conformers by order (median best RMSD Å / ≤1 Å count):

| arm | order | k=1 | k=3 | k=5 | k=10 |
|---|---|---:|---:|---:|---:|
| rdkit-v3 | seed | 1.73 / 71 | 1.33 / 108 | 1.24 / 126 | 0.99 / 151 |
| rdkit-v3 | energy | 1.74 / 79 | 1.37 / 102 | 1.25 / 116 | 1.10 / 134 |
| rdkit-v3 | eprune0.5 | 1.74 / 79 | 1.32 / 113 | 1.13 / 130 | 0.93 / 159 |
| rdkit-v3 | eprune1.0 | 1.74 / 79 | 1.25 / 121 | 1.07 / 138 | 0.92 / 167 |
| rdkit-v3-postmin10 | seed | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| rdkit-v3-postmin10 | energy | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| rdkit-v3-postmin10 | eprune0.5 | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| rdkit-v3-postmin10 | eprune1.0 | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| rdkit-v3-postmin10-distance | seed | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |
| rdkit-v3-postmin10-distance | energy | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |
| rdkit-v3-postmin10-distance | eprune0.5 | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |
| rdkit-v3-postmin10-distance | eprune1.0 | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |
| rdkit-v3-prune10 | seed | 1.58 / 83 | 1.16 / 127 | 1.01 / 145 | 0.93 / 164 |
| rdkit-v3-prune10 | energy | 1.58 / 83 | 1.16 / 127 | 1.01 / 145 | 0.93 / 164 |
| rdkit-v3-prune10 | eprune0.5 | 1.58 / 83 | 1.12 / 128 | 1.01 / 146 | 0.93 / 164 |
| rdkit-v3-prune10 | eprune1.0 | 1.58 / 83 | 1.11 / 128 | 1.01 / 146 | 0.93 / 164 |
| chematic-compact10 | seed | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| chematic-compact10 | energy | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| chematic-compact10 | eprune0.5 | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| chematic-compact10 | eprune1.0 | 1.73 / 79 | 1.16 / 133 | 1.00 / 150 | 0.91 / 169 |
| chematic-compact10-distance | seed | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |
| chematic-compact10-distance | energy | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |
| chematic-compact10-distance | eprune0.5 | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |
| chematic-compact10-distance | eprune1.0 | 1.63 / 80 | 1.08 / 137 | 0.95 / 160 | 0.88 / 175 |

Paired best-of-all optimized RMSD (difference > 0.1 Å):

- rdkit-v3 vs rdkit-v3-postmin10: first better 150, second better 0, within 0.01 Å 122
- rdkit-v3 vs rdkit-v3-postmin10-distance: first better 153, second better 26, within 0.01 Å 32
- rdkit-v3 vs rdkit-v3-prune10: first better 162, second better 0, within 0.01 Å 112
- rdkit-v3-postmin10 vs rdkit-v3-postmin10-distance: first better 63, second better 82, within 0.01 Å 46
- rdkit-v3-postmin10 vs rdkit-v3-prune10: first better 61, second better 48, within 0.01 Å 157
- rdkit-v3-postmin10-distance vs rdkit-v3-prune10: first better 100, second better 71, within 0.01 Å 37
- chematic-compact10 vs rdkit-v3: first better 0, second better 150, within 0.01 Å 122
- chematic-compact10 vs rdkit-v3-postmin10: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10 vs rdkit-v3-postmin10-distance: first better 63, second better 82, within 0.01 Å 46
- chematic-compact10 vs rdkit-v3-prune10: first better 61, second better 48, within 0.01 Å 157
- chematic-compact10 vs chematic-compact10-distance: first better 63, second better 82, within 0.01 Å 46
- chematic-compact10-distance vs rdkit-v3: first better 26, second better 153, within 0.01 Å 32
- chematic-compact10-distance vs rdkit-v3-postmin10: first better 82, second better 63, within 0.01 Å 46
- chematic-compact10-distance vs rdkit-v3-postmin10-distance: first better 0, second better 0, within 0.01 Å 300
- chematic-compact10-distance vs rdkit-v3-prune10: first better 100, second better 71, within 0.01 Å 37
