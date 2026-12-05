# Retrying unfinished quality-search conformers

The quality profile may return unfinished MMFF conformers even when it has found a converged minimum. The optional retry continues a bounded number of unfinished candidates, in ascending energy order, for a caller-specified number of MMFF iterations. A retry is retained only with a non-error status, finite energy no greater than both the previously reported energy and the starting energy recomputed in the retry field, and declared stereo evaluable and satisfied. The reported energy is evaluated at the returned position. An improved retry that still has status 1 remains status 1. Output order is unchanged, and unchanged original candidates have not passed this additional stereo gate. Zero retry count or iteration budget preserves the original result.

## Development comparison

The [probe](../scripts/benchmarks/quality_retry_development.py) compared the candidate wheel with itself at zero retry budget versus retrying up to four candidates for 400 further iterations. It uses 31 existing Prime development result records, seed 42, four requested outputs and 200 initial MMFF steps. Nine records had no RDKit-assigned tetrahedral CIP or E/Z label and were excluded; all 22 other inputs completed, yielding 88 conformers in each arm. RDKit atom order, element and bond order were checked against chematic before comparing assigned CIP and E/Z stereo. The serial zero-budget run preceded the retry run on each input, with one timing sample each and `RAYON_NUM_THREADS=1`.

| Measurement | Before | With retry |
| --- | ---: | ---: |
| Status 0 / status 1 | 36 / 52 | 69 / 19 |
| Checked stereo mismatches or unassigned labels | 0 | 0 |

All 52 initially unfinished conformers were changed; the 19 still unfinished retain status 1. No output energy increased by more than 1e-8 kcal/mol, and each candidate's reported energy matched a fresh chematic MMFF evaluation to the recorded precision. RDKit 2026.09.3 independently scored the same coordinates: the maximum absolute chematic–RDKit MMFF energy difference was 3.13e-13 kcal/mol before and 1.71e-13 afterwards. All 36 before and all 69 after conformers with status 0 had a maximum absolute RDKit gradient component at most 0.01 kcal/mol/Å; the maximum was 0.00360 in both arms. This is a check at these coordinates, not evidence of a global minimum. The median per-molecule retry/zero-budget time ratio was 1.07, with range 1.00–1.35. These are single serial timings and not a speed guarantee. [Per-record data](2026-12-05-quality-retry/prime-development.json) includes each status, energy, stereo check, exclusion and the extension, script and corpus hashes.

The locally built macOS arm64 CPython 3.12.13 candidate wheel had SHA-256 `485798b07665a6630a742b9e1abc872ace2f058cadfe1511eb22c7a7f98ec843`; it is not a published release. It was built from the candidate runtime before a subsequent documentation-only wording change. RDKit was 2026.09.3. Reproduce from the repository root with the candidate wheel and RDKit installed:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_retry_development.py --output result.json
```

This is exposed development data, not a holdout. Status 0 is the optimizer's convergence flag, not independent proof of a physical minimum. The comparison does not establish RMSD, conformer diversity, general stereochemical safety, performance on other platforms or published-wheel parity. It does not address the existing default-pool torsion threshold failure.

## Mirrored Platinum development reference poses

A second, exploratory [probe](../scripts/benchmarks/quality_retry_platinum_development.py) compares the unmodified quality profile, the profile with up to four 400-step retries, and RDKit 2026.09.3 ETKDGv3 plus 200-step MMFF. It selects the first 20 development records ordered by SHA-256 of name from the existing scaffold split and requests four returned conformers per arm. The profile internally attempts more than four embeddings; RDKit requests four, so this is **not an equal-attempt or equal-time comparison**. All arms use seed 42 and one thread. Timings measure generation and MMFF only, once per arm, in fixed quality/quality-retry/RDKit order; RMSD and checks are outside those times.

The input is a mirrored gzipped SDF (archive SHA-256 `8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77`). It does not have the same byte hash as the source named in the split. The probe checks every selected record's name and index against the split and its isomeric graph against the indexed exposure manifest; heavy atom coordinates are retained when explicit hydrogens are removed. These checks do **not** establish that the mirror's reference coordinates are byte-identical to the split's original source. They do not turn this exposed development subset into a holdout. The graph checks, exclusions, source and script hashes are in [the results](2026-12-05-quality-retry/platinum-development.json).

| Measurement | Quality | Quality + retry | RDKit |
| --- | ---: | ---: | ---: |
| Inputs / returned conformers | 20 / 80 | 20 / 80 | 20 / 80 |
| MMFF status 0 / status 1 | 58 / 22 | 76 / 4 | 29 / 51 |
| Best heavy-atom RMSD ≤1.0 / 1.5 / 2.0 Å | 7 / 12 / 13 | 7 / 12 / 14 | 9 / 12 / 16 |
| Median best RMSD (Å) | 1.286 | 1.286 | 1.249 |
| Median generation and MMFF time (s) | 0.216 | 0.238 | 0.093 |
| Conformers with checked stereo mismatch / coarse geometry violation | 0 / 0 | 0 / 0 | 0 / 0 |

Best RMSD uses RDKit `GetBestRMS` with at most 100,000 matches and includes unfinished candidates. Compared with the original profile, retry improved best RMSD on 2 molecules, worsened it on 3 and changed it by no more than 1e-6 Å on 15; it does not guarantee pose recovery. Restricting to status-0 candidates, the number of molecules with at least one qualifying conformer was 19 / 19 / 10; recovery within 1.0 / 1.5 / 2.0 Å was 7 / 12 / 13, 7 / 12 / 14, and 5 / 9 / 9 respectively. Geometry uses the existing loose UFF-relative bond and angle thresholds and heavy-atom clash screen. Stereo covers RDKit-assigned tetrahedral CIP and E/Z only. The 20 cases and single serial timings do not establish general physical quality or speed; candidate budgets differ and no equal-time experiment was performed.

The measurement uses the same local candidate wheel identified above, not a published wheel. Reproduce with the exact mirror archive, the selected wheel, RDKit and NumPy installed:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_retry_platinum_development.py \
    --sdf-gz /path/to/mirrored-platinum.sdf.gz --output result.json --limit 20
```

### Measured-time comparison

A separate [probe](../scripts/benchmarks/quality_retry_equal_time_development.py) runs the retry profile first, then gives RDKit the elapsed time of that call as its per-molecule budget. RDKit repeatedly runs one ETKDGv3 embedding and up to 200 MMFF iterations with seeds `42 * attempt`, retaining only candidates whose complete embedding, optimization and coordinate extraction finish within that budget. It includes molecule copies and parameter setup in RDKit's timed work. Scoring is outside both arms. A running RDKit attempt is not preempted; if it finishes late, the candidate is discarded. The late work is not included among accepted results, and the measured wall time can exceed the budget. This is a usable-results deadline rather than a hard CPU-time limit. Each arm runs serially with one thread; fixed ordering and the quality profile's fixed four-output limit can affect the comparison.

Each of the same 20 exposed development records was measured three times with the pinned local wheel and mirror; these are **60 paired runs on 20 inputs**, not 60 independent molecules. All runs returned at least one candidate per arm. For each molecule, the table uses the median of its three best RMSDs, including unfinished candidates:

| Measurement | Quality + retry | RDKit within measured budget |
| --- | ---: | ---: |
| Molecules with median best RMSD ≤1.0 / 1.5 / 2.0 Å | 7 / 12 / 14 | 8 / 13 / 16 |
| Median of the 20 per-molecule median best RMSDs (Å) | 1.286 | 1.201 |
| Returned conformers across 60 runs | 240 | 333 |
| Status 0 / status 1 across 60 runs | 228 / 12 | 98 / 235 |
| Checked stereo mismatches / coarse geometry violations | 0 / 0 | 0 / 0 |

Across the 60 pairs, RDKit attempted a median of 6 embeddings and returned a median of 5 before the deadline. All 60 runs had one late attempt excluded; the maximum observed overrun was 0.087 s, and no run hit the 128-attempt cap. The median measured chematic budget was 0.233 s. Restricting each pair to status-0 conformers, at least one was returned in 57 / 30 pairs for quality / RDKit, with RMSD ≤1.0 / 1.5 / 2.0 Å in 21 / 36 / 42 and 12 / 27 / 27 pairs respectively. Status 0 is the optimizer's reported convergence status; the reference and stereochemistry limits from the preceding section still apply. Fixed seeds, a single host, small exposed data and fixed execution order limit generalization; this result does not prove either engine's overall superiority.

[Per-pair results](2026-12-05-quality-retry/platinum-development-equal-time.json) record every deadline, accepted and late count, conformer status, RMSD, stereo and coarse geometry check. The helper, archive, split and extension hashes identify the tested inputs. Reproduce with the same archive and candidate wheel:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_retry_equal_time_development.py \
    --sdf-gz /path/to/mirrored-platinum.sdf.gz --output result.json --limit 20 --repeat 3
```

### Duplicate conformers and a larger-pool prototype

The quality profile ranks by energy and can return multiple geometries from the same basin. On the same 20 mirrored development records with four outputs, [this probe](../scripts/benchmarks/quality_diversity_development.py) used RDKit's symmetry-aware heavy-atom `GetBestRMS` (up to 100,000 atom matches) for all six pairs within each ensemble. At least one pair was closer than 0.1 Å for 14/20 molecules before the additional retry, 16/20 after it, and 5/20 for the four-output RDKit arm. The total number of such pairs was 28, 34 and 10 respectively. These are small fixed-seed samples; a close pair is not a claim about chemical identity under all automorphisms, and symmetry matching may reach its cap.

The same probe tried a **research prototype**: run the four-output retry profile and an additional eight-output retry profile, merge them, order converged entries before unfinished and then by energy, and greedily keep at most four whose symmetry-aware RMSD is at least 0.5 Å from every previously kept entry. It does not promise to preserve the lowest unfinished-energy candidate. All 20 comparisons completed. The prototype removed all pairs below 0.1 Å, but returned fewer than four conformers for 8 molecules (three returned 3, three returned 2, two returned 1). The number of molecules with any result within 1.0 / 1.5 / 2.0 Å of the reference stayed at 7 / 12 / 14; best RMSD improved for 6, worsened for 5, and changed by at most 1e-6 Å for 9. No checked stereo mismatches were observed. Median total prototype/baseline elapsed time was 2.99, based on one fixed-order timing per molecule and including the baseline call and greedy symmetry comparisons. The prototype is **not adopted**: it reduces duplicates but does not improve the threshold recovery counts on this sample and incurs more work. It is not an equal-time comparison with RDKit or evidence about an unseen holdout.

[Per-case results](2026-12-05-quality-retry/platinum-development-diversity.json) include pairwise distances, timings, energies, returned counts, stereo checks and input hashes. The mirror provenance and heavy-atom reference limitations above apply. Reproduce with the same local candidate wheel and mirror:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_diversity_development.py \
    --sdf-gz /path/to/mirrored-platinum.sdf.gz --output result.json --limit 20
```
