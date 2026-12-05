# 1–4 distance FMA probes on macOS arm64

These are exploratory changes, **not production changes**. RDKit's [2026.09.3 bounds builder](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/GraphMol/DistGeomHelpers/BoundsMatrixBuilder.cpp) uses cis/trans 1–4 distance functions; their geometric formulas are shown in the [RDKit geometry reference](https://www.rdkit.org/docs/cppapi/Geometry_2Utils_8h_source.html). Whether a particular sum is fused in a compiled wheel depends on the compiler and target. The [dy patch](dy-fma.patch) changes the aarch64 FMA operand order for the y component in both functions. The [combined patch](combined-fma.patch) also applies the independently examined 1–3 inner-sum FMA from the [preceding probe](../2026-12-05-bounds-inner-fma/README.md). Neither was measured on Linux arm64.

The reference source is `03be11ada` from PR #1523; each candidate was built separately from that source. All are local macOS arm64 CPython 3.12 source wheels, not published chematic wheels:

- baseline SHA-256 `ea8e40b9de1aef4aad7ab0787aecf20d0ba13462f5abdb421638e4fc2c45ba0e`
- 1–4 dy FMA SHA-256 `016c4ee53054ff08cd691c3331e0491e936d7c472184efdb13a8cf64f6221bb6`
- combined 1–3 and 1–4 FMA SHA-256 `96b02bdaac182c05cab2fa85825d4281231b5a03d727fce5c548e49f410bf01d`
- RDKit 2026.09.3 wheel SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`

## Bounds matrices

The sample, matrix generation, exclusions and indexed-graph checks are the same as the [1–3 probe](../2026-12-05-bounds-inner-fma/README.md): one macrolactam plus 492 RDKit-embeddable drug-like inputs. RDKit aromatic bonds are allowed to correspond to chematic aromatic, single or double bonds in the graph check, so it is not a general graph-equivalence proof. The [1–4 data](dy-bounds.json) and [combined data](combined-bounds.json) retain each input, status and comparison.

| Macrocycle configuration | Baseline | 1–4 dy FMA | Combined |
| --- | ---: | ---: | ---: |
| Exact raw matrices | 8 / 493 | 25 / 493 | 180 / 493 |
| Different raw cells | 11,153 | 6,547 | 2,248 |
| Raw cells moved closer / farther to RDKit | — | 4,606 / 0 | 8,930 / 24 |
| Different smoothed cells | 40,689 | 30,359 | 14,776 |
| Smoothed cells moved closer / farther | — | 10,618 / 254 | 26,698 / 740 |

The macrolactam's 34×34 matrix had 8 nonidentical raw cells at baseline, 5 with the dy patch and none with the combined patch. Across the 493 cases the largest absolute deviation remained 2.67e-15 Å raw and 1.42e-14 Å smoothed for all arms. The combined patch reduced a molecule's maximum smoothed deviation on 274 cases and increased it on 2. These numbers measure wheel agreement, not physical quality.

## End-to-end ETKDG

The same 500 drug-like rows were tested without the added macrolactam; 6 multi-fragment inputs and 2 RDKit failures were excluded. Each arm embedded all 492 remaining inputs. The [baseline](../2026-12-05-bounds-inner-fma/baseline-quality.json), [1–4](dy-quality.json), and [combined](combined-quality.json) outputs use the same independent RDKit oracle, seed 42, atom/connectivity checks, stereo labels and symmetry-aware proper-rotation RMSD as the preceding probe.

| Measurement | Baseline | 1–4 dy FMA | Combined |
| --- | ---: | ---: | ---: |
| All unaligned coordinates within 0.01 Å | 206 / 492 | 204 / 492 | 209 / 492 |
| Symmetry-aware heavy-atom RMSD <0.01 Å | 331 / 492 | 330 / 492 | 330 / 492 |
| Symmetry-aware heavy-atom RMSD <0.1 Å | 454 / 492 | 455 / 492 | 452 / 492 |
| Symmetry-aware heavy-atom RMSD median / p95 (Å) | 0.00301 / 0.2471 | 0.00330 / 0.2060 | 0.00346 / 0.2806 |
| Checked specified labels inverted or unassigned | 0 / 198 | 0 / 198 | 0 / 198 |

For unaligned matching, dy gained 10 and lost 12 cases; combined gained 11 and lost 8. The 1–4 patch improves the p95 but decreases the unaligned match count. The combined patch increases that count, yet worsens the symmetry-aware p95 and reduces the <0.1 Å count. These are mixed results on one fixed sample, not evidence of improved physical geometry. Neither patch is adopted. Three other 1–4 evaluation-order probes on the first 101 inputs each reduced exact matrices from 3 to 1–2; they were not taken to the full sample.

## Reproduce

From a disposable checkout of `03be11ada`, use the 501-input macrolactam-plus-seed-7 corpus file described in the [preceding probe](../2026-12-05-bounds-inner-fma/README.md). Dump baseline matrices with `cargo run -p chematic-3d --example rdkit_bounds_dump -- /path/to/input.smi > baseline.jsonl`, apply exactly one patch with `git apply --unidiff-zero /path/to/patch`, and dump candidate matrices. With RDKit, NumPy and a baseline chematic wheel available, compare with `scripts/benchmarks/compare_bounds_inner_fma.py --baseline baseline.jsonl --candidate candidate.jsonl --output bounds.json`. Build separate release wheels and run `scripts/benchmarks/etkdg_wheel_quality_differential.py --sample 500 --output quality.json` in each environment. The local quality script differed only by a fixed repository-root path and had SHA-256 `2be50763c6002dd2a622b8709e881b0b678b5f9b36abb5900a6b`.
