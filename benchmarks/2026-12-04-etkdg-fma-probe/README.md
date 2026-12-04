# ARM64 fused multiply-add probes for ETKDG

These are exploratory changes, not production fixes. The source baseline is chematic commit `7883331873aa416ce846ac5cca875ed9530ab8d4` from PR #1500, including its negative-energy BFGS convergence fix. The matrix-vector, squared-distance, energy and combined patches were each applied independently to that baseline.

The tests ran on macOS 27.0.1 arm64, CPython 3.12.13 and the published RDKit 2026.9.3 wheel. The published wheel's `ForceField::minimize` machine code includes fused multiply-add instructions, observed with `otool -tvV` on `libRDKitForceField.1.dylib`. That observation does not prove which source expressions use them, nor that the two probes reproduce its arithmetic.

## BFGS matrix-vector accumulation

[`matvec.patch`](matvec.patch) changes only the matrix-vector accumulation in BFGS to use `mul_add` on aarch64. A local release wheel with the patch was tested against a local release baseline wheel. The [ETKDG results](etkdg.json) use the pinned 10k corpus, 500 SMILES selected with seed 7 and ETKDGv3 embedding seed 42. RDKit embedded 492 inputs, and both chematic wheels embedded all 492. Coordinate matching requires every unaligned coordinate to differ by less than 0.01 Å.

| Outcome | Baseline | Matrix-vector FMA |
|---|---:|---:|
| Matches | 206/492 | 205/492 |
| Matched by both | 197 | 197 |
| Changed from mismatch to match | — | 8 |
| Changed from match to mismatch | — | 9 |

The [MMFF results](mmff.json) use 479 molecules with RDKit-generated shared initial coordinates, MMFF94 and a 200-iteration limit, as in PR #1500. Both variants match RDKit convergence status for 479/479, and have no exceptions. Baseline and FMA respectively match final energies within 1e-4 kcal/mol for 472 and 471 cases, and unaligned coordinates within 0.01 Å for 474 and 475 cases. Using 1e-8 as an exploratory threshold for change in absolute deviation from RDKit, 26 energy deviations improved and 21 worsened. This is not evidence of improved molecular quality.

The existing Rust `upper_triangle_update_is_bit_identical_to_dense_update` test fails on arm64 with this probe because its dense comparison uses non-fused arithmetic. The probe was not adopted. The source wheel hashes, corpus hash, platform, exclusions and per-molecule results are in the JSON files. Both source wheels report 1.2.13 but are local builds, not the published wheel.

## Distance accumulation

[`distance.patch`](distance.patch) instead fuses the sum of squared distances in the plain distance-geometry force field on aarch64. It was tested in the existing Rust `rdkit_dg_check` example on the 286 inputs that failed the 0.01 Å full-ETKDG check in the baseline. RDKit's smoothed bounds were supplied to both paths. All 286 RDKit plain-DG embeddings succeeded. At the example's 1e-8 Å coordinate threshold, 117/286 matched without the patch and 114/286 with it. The two plain-DG paths generate their initial coordinates independently and use the example's plain `EmbedParameters`, so this does not isolate only the force field or establish full ETKDG parity. The generated reference JSONL SHA-256 was `6bccfda54d41b97e51b7314693b4506ee841495f626b0c0f626358a8463140cb`.

## Distance-violation energy accumulation

[`energy.patch`](energy.patch) fuses only `accum += weight * val * val` in the distance-violation energy. The published RDKit wheel's `DistViolationContribs::getEnergy` contains fused multiply-add instructions in its fixed-dimension loops, as inspected with `otool -tvV` on `libRDKitDistGeometry.1.dylib`. This observation alone does not establish that every operation or optimization trajectory matches.

On the same 286 plain-DG cases and same source baseline, both versions matched RDKit within 1e-8 Å on the same 117 cases; no cases crossed the threshold. The unaligned maximum coordinate difference changed for 111 cases: it decreased for 49 and increased for 62. The largest difference was 1.1384 Å for the baseline and 1.1578 Å for the probe. [Per-case results](energy.json) include inputs and both deviations. These values are deviations from RDKit, not quality scores. The probe was not adopted.

## Identical input and combined arithmetic

The [identical-input experiment](same-input/README.md) passes the same RDKit-generated initial coordinates and bounds to the distance-violation contribution of the published wheel and chematic. On 245 cases with no specified chiral center, fusing both squared-distance and energy accumulation matched every energy and gradient exactly. This is a single force-field contribution evaluated at one point, not the entire optimizer.

[`combined.patch`](combined.patch) applies these two changes together. On the 286-case plain-DG check, matches within 1e-8 Å changed from 117 to 113: three gained and seven lost. The independently generated initial coordinates still differ, and no quality conclusion follows. [Per-case results](combined-plain.json) retain both deviations.

On the 492-case full ETKDGv3 wheel comparison, matches within 0.01 Å remained 206, with seven gained and seven lost; both builds produced all 492. [Per-case results](combined-etkdg.json) record both arms. The baseline and combined local wheel SHA-256 values are `788ebe2b00b1939d22db21275fc77a3cec4293df476c6a6b4f70e14a323d8cc0` and `3d24a7f0e6d748d8e57b38acbb05c71f871568dab9b009a9c32d41798abd6064`, respectively. Both are source builds, not releases. The combined patch was not adopted.

## Reproduction

Use a disposable checkout of baseline commit `7883331873aa416ce846ac5cca875ed9530ab8d4` and apply one patch at a time. Build and install each candidate into its own site directory. The MMFF comparison is:

```sh
python scripts/benchmarks/mmff_bfgs_wheel_differential.py --rdkit /path/to/rdkit-site \
  --arm baseline=/path/to/baseline-site --arm matvec_fma=/path/to/fma-site --output mmff.json
```

For ETKDG aggregate counts, `scripts/benchmarks/bench_etkdg_seed_parity.py` on that baseline compares the two site directories using `--sample 500 --rdkit ... --arm ...`. The per-case ETKDG output above used the enhanced script at commit `e489fbe4245d4c7bdcf794c207291ea13669a252` from PR #1494. Keep that script under `scripts/benchmarks/` so it resolves the same corpus.

For the distance probe, extract the `bfgs_abs` mismatch SMILES in order from `etkdg.json`, then run `crates/chematic-3d/examples/rdkit_dg_gen.py` with the pinned RDKit wheel and pass the resulting JSONL to the release `rdkit_dg_check` example before and after applying `distance.patch`. Do not combine it with `matvec.patch` for this comparison.

For the energy probe, apply [`report-cases.patch`](report-cases.patch) to the same baseline to emit a per-case result from `rdkit_dg_check`; run it on the same reference JSONL, apply `energy.patch`, and run it again. `report-cases.patch` changes the example's reporting only. The energy patch is independent of both other arithmetic patches. Neither experiment supplies identical initial coordinates to both implementations.

For the combined probe, apply `report-cases.patch` to the baseline, run the plain-DG example, then apply `combined.patch` and run it again. Build a separate release wheel with the combined patch and use the enhanced ETKDG script cited above to compare it with the baseline wheel. The identical-input experiment has its own [instructions](same-input/README.md).
