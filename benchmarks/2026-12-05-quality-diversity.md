# Diversity preference during quality-search candidate selection

The quality-oriented search can select multiple near-identical low-energy results from its existing candidate batches. An opt-in `diversity_rmsd` prefers candidates separated by the requested fixed-index, heavy-atom rigid-alignment RMSD at each existing selection step. It keeps the lowest finite-energy candidate as the first selection, greedily considers the existing priority order, and fills vacant slots with deferred near-duplicates if necessary. Zero is the existing selection path. The check does not enumerate equivalent atom permutations; subsequent MMFF retries can converge different selected candidates to the same basin. It does not guarantee diversity or recover every alternative pose.

## Development comparison

The [probe](../scripts/benchmarks/quality_diverse_equal_time_development.py) measured the same locally built candidate wheel with threshold 0 and 0.1 Å, both with four returned candidates and up to four 400-step MMFF retries. It then allowed RDKit 2026.09.3 one-conformer ETKDGv3/MMFF attempts within the measured positive-threshold run's wall time, retaining only attempts completed by that deadline. All use seed 42 and one thread. Selection uses fixed atom indices; the independent pairwise evaluation uses RDKit's symmetry-aware `GetBestRMS` with at most 100,000 matches.

Twenty exposed Platinum development records from the pinned mirror were measured three times each, for **60 paired runs on 20 molecules**, not 60 independent molecules. Every arm produced at least one conformer per run. The checked-in [per-run output](2026-12-05-quality-diversity/platinum-development-equal-time.json) contains status, energy, all pairwise RMSDs, reference RMSDs, stereo and coarse geometry checks, timing and input hashes.

| Measurement | Threshold 0 | Threshold 0.1 Å | RDKit deadline |
| --- | ---: | ---: | ---: |
| Molecules with median best reference RMSD ≤1.0 / 1.5 / 2.0 Å | 7 / 12 / 14 | 8 / 12 / 14 | 8 / 13 / 16 |
| Median of per-molecule median best RMSDs (Å) | 1.286 | 1.286 | 1.201 |
| Returned conformers over 60 runs | 240 | 240 | 327 |
| Conformers with status 0 / status 1 | 228 / 12 | 228 / 12 | 95 / 232 |
| Within-ensemble pairs at symmetry-aware RMSD <0.1 Å | 102 | 54 | Not measured |
| Runs with at least one such pair | 48 | 27 | Not measured |
| Checked stereo mismatches / coarse geometry violations | 0 / 0 | 0 / 0 | 0 / 0 |

Best RMSD includes unfinished conformers. Relative to threshold zero, the 0.1 Å arm improved best reference RMSD in 3 of the 60 pairs, worsened it in 3 and stayed within 1e-6 Å in 54; these repeat outcomes correspond to one improved and one worsened molecule. The lowest reported energy did not increase in this sample. The median paired elapsed-time ratio was 1.001 (range 0.960–1.059); baseline always ran before the diversity arm and there are only three serial samples per molecule. This is not a general speed guarantee. In both chematic arms 57/60 runs returned a status-0 candidate; within 1.0 / 1.5 / 2.0 Å the counts were 21 / 36 / 42 and 24 / 36 / 42. RDKit returned one in 30/60 runs, with 12 / 27 / 27 within those thresholds.

The RDKit deadline is not preemptive: all 60 runs had one attempt finish too late and be excluded; the largest observed wall-time overrun was 0.059 s. RDKit was limited to 128 attempts but never hit that cap. Its returned conformer count therefore differs from the four-output quality profile. The single host, fixed seeds, fixed execution order and exposed development subset prevent a general superiority claim. Stereo checks cover assigned tetrahedral CIP and E/Z labels only; geometry uses loose existing bond, angle and clash thresholds. The mirror's compressed archive hash is pinned, and names, indices and isomeric graphs are checked against the split and exposure manifest, but the mirror's reference-coordinate identity to the split's original differently hashed source is not established.

The local macOS arm64 CPython 3.12.13 candidate wheel SHA-256 was `2399dfae3cffbfbb38d72aaf389ea9cc27af0abb84b5abc68a9b62c73e7a0494`; it is not a published release. Reproduce with the same candidate wheel, RDKit, NumPy and pinned mirror installed or available:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_diverse_equal_time_development.py \
    --sdf-gz /path/to/mirrored-platinum.sdf.gz --output result.json --limit 20 --repeat 3
```
