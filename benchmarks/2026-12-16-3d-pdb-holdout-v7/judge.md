Same-seed parity with the local RDKit wheel (matched / compared):

| Platform | bounds | ETKDG | MMFF energy | MMFF optimize |
|---|---:|---:|---:|---:|
| linux (Linux-7.0.0-1020-azure-x86_64-with-glibc2.43) | 299 / 299 | 299 / 299 | 299 / 299 | 297 / 297 |
| windows (Windows-2025Server-10.0.26100-SP0) | 299 / 299 | 299 / 299 | 299 / 299 | 297 / 297 |
| macos (macOS-26.7.3-arm64-arm-64bit) | 0 / 299 | 94 / 299 | 299 / 299 | 288 / 297 |

| Arm | seed 1 top-1/5/10 | seed 42 top-1/5/10 | seed 2026 top-1/5/10 | total top-1/5/10 |
|---|---:|---:|---:|---:|
| `chematic` | 108 / 162 / 188 | 109 / 159 / 175 | 107 / 162 / 183 | 324 / 483 / 546 |
| `chematic-compact10-distance` | 107 / 193 / 210 | 120 / 190 / 203 | 126 / 190 / 199 | 353 / 573 / 612 |
| `rdkit-v3` | 114 / 162 / 188 | 119 / 159 / 176 | 113 / 162 / 183 | 346 / 483 / 547 |
| `rdkit-v3-postmin10` | 114 / 182 / 200 | 118 / 183 / 206 | 113 / 189 / 202 | 345 / 554 / 608 |
| `rdkit-v3-postmin10-distance` | 107 / 193 / 210 | 120 / 190 / 203 | 126 / 190 / 199 | 353 / 573 / 612 |
| `rdkit-v3-prune10` | 118 / 176 / 198 | 108 / 177 / 192 | 116 / 175 / 192 | 342 / 528 / 582 |

Scored in every arm: seed 1: 299/300, seed 42: 299/300, seed 2026: 299/300

Verdict: 1_parity_linux_windows_every_lane = met, 2_top5_total_at_least_every_rdkit = met, 3_top10_total_at_least_every_rdkit = met, 4_top1_total_above_every_rdkit_default_recipe = met, 5_top1_total_at_least_rdkit_same_recipe = met, 6_no_chematic_timeouts = met

Secondary (reported, not judged): parity_macos_every_lane = False, top1_total_above_rdkit_same_recipe = False, top5_total_above_every_rdkit = False
