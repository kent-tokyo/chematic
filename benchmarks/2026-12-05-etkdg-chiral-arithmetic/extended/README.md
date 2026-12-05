# Extended chiral and fourth-coordinate experiments

These files retain the follow-up measurements described in the [parent report](../../2026-12-05-etkdg-chiral-arithmetic.md). They do not alter the production implementation. The inputs are exposed development samples and the reference structures are not an independently verified holdout. The candidate changes both chiral-volume and fourth-coordinate gradients together, so the measurements do not isolate their individual effects.

`gradient-correction.patch` applies to source commit `0b4176d195ae3baef3c57c8884c1525024b1ad96`; it includes a finite-difference unit test. It is experimental and changes the default compatibility implementation if applied. The macOS arm64 CPython 3.12 baseline, FMA and corrected wheels have SHA-256 `603cec63bc3d962e8cea983f7f0098d26ef6f84ff987b32d7b9b6767ac9242c4`, `83ed84a1edcc3f6e0bbd917411c53b48eb042c2ab03fe91317f105e2d76c8270` and `fe6c1b11d60f6f4aee5d704007b81cc24f0008be868d5b943ab57cc389250a45`; RDKit 2026.09.3 wheel is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The corrected wheel used `CARGO_PROFILE_RELEASE_LTO=false`. Wheel artifacts are not distributed here.

`gradient-{original,followup}-quality.json.gz` contain the 492 and 494 RDKit-eligible input rows, coordinate RMSDs and stereo checks for the corrected wheel. The baseline rows are in the parent directory as `quality-{original,followup}-baseline.json.gz`. Each `*-energy.json.gz` contains the RDKit MMFF94 energy at that wheel's own generated coordinates; `fma-*-base-energy.json.gz` also contains the RDKit-generated reference energy. No energy minimization was performed. Missing parameters and input failures are recorded per case. The `fma` positional argument of `energy-probe.py` selects the candidate-only scoring path; it is used for the corrected wheel too and does not assert that its patch uses FMA. Compare energies only for paired `ok` rows with matching index and SMILES.

`platinum-{base,corrected}.json.gz` contain all 404 selected reference records, including two input exclusions. `platinum-probe.py` is the measured probe with its checkout path made relative and its three stereo helpers copied into `stereo_reference.py`; `platinum-summary.py` replaces fixed temporary filenames with arguments. The measured script hash stored in the existing rows therefore differs from this portable adaptation. The measured script and geometry/stereo provenance remain in each output. Files ending in `-original.py` retain the exact measured scripts with their original absolute paths; use the adapted scripts for a different checkout. The adapted baseline probe was rerun with the same wheels and all 404 per-case rows matched the archived baseline exactly. The adapted energy probe likewise reproduced all 492 corrected original-sample rows.

To rerun the Platinum baseline or candidate, install the appropriate wheel, pinned RDKit wheel and NumPy in a CPython 3.12 environment. Supply the pinned mirrored archive separately; its SHA-256 must be `8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77`. The split is the repository's `validation/results/platinum-diverse-scaffold-split-audited-2026-11-21.json` (SHA-256 `da9b171d80e2fb4c1da8b443dcbb886660050ce4834ad2ebb4c5a9996818b16b`). The mirror's coordinates have not been independently verified against the split's original source.

```sh
bench=benchmarks/2026-12-05-etkdg-chiral-arithmetic/extended
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 "$PYTHON" "$bench/platinum-probe.py" \
  --archive "$PLATINUM_ARCHIVE" \
  --split validation/results/platinum-diverse-scaffold-split-audited-2026-11-21.json \
  --candidate-wheel "$CHEMATIC_WHEEL" --rdkit-wheel "$RDKIT_WHEEL" --output /tmp/platinum.json
gzip -dc "$bench/platinum-base.json.gz" > /tmp/platinum-base.json
gzip -dc "$bench/platinum-corrected.json.gz" > /tmp/platinum-corrected.json
"$PYTHON" "$bench/platinum-summary.py" /tmp/platinum-base.json /tmp/platinum-corrected.json
```

To rerun the corrected candidate's original-sample energy, install its wheel and RDKit 2026.09.3, then run:

```sh
bench=benchmarks/2026-12-05-etkdg-chiral-arithmetic
gzip -dc "$bench/quality-original-fma.json.gz" > /tmp/chiral-original-input.json
"$PYTHON" "$bench/extended/energy-probe.py" fma /tmp/chiral-original-input.json /tmp/gradient-energy.json
```

The energy probe uses the selected inputs and exclusions in its supplied quality result; it does not verify the wheel hash by itself. Verify the installed wheel separately. For the coordinate and stereo rerun, use the parent report's `etkdg_wheel_quality_differential.py` commands with the corrected wheel. Counts and p95 use the paired recorded rows, not the RMSD of the two chematic candidates.

`extraction-check-dg.rs.gz` and `chiral-safe-wrapper.rs` preserve the exact local debug instrumentation and wrapper used for the 2,000 synthetic and 44 macrocycle-derived input comparison. They refer to `/private/tmp` files and are inspection artifacts, not production modules or a portable test harness. The original baseline arithmetic was unchanged in the wrapper; the debug result does not prove equivalence in optimized builds or inside an actual full embedding.
