# Fused-arithmetic experiment for ETKDG stereochemical minimization

This is a macOS arm64 research experiment, **not an adopted library change**.
In the [previous two-case diagnostic](../2026-12-06-etkdg-stereo-trajectory/README.md),
tiny differences at a shared 4D initial state grew during first minimization.
Here we test previously explored fused arithmetic in the distance and chiral
fields, plus the BFGS minimizer, and measure both the isolated field and full
embedding. The experimental changes are in `experimental.patch.gz` and include
test-only diagnostics. They are not guarded for other targets and must not be
applied to a release as-is.

## Shared initial state

The two exposed macrocycle states, source-generated bounds and chiral sets,
and wheel-assisted comparator are exactly those in the previous report. That
comparator calls the pinned RDKit wheel for distance/chiral terms and BFGS but
uses a Python callback based on the public source formula for the fourth
coordinate penalty. RDKit's actual fourth coordinates and actual chiral sets
were not observed. Consequently this is not a complete RDKit trajectory.

Fusing distance and chiral arithmetic made initial field energies and all
gradient components exactly equal to this comparator for both states. With
BFGS unchanged, 400-step maximum coordinate differences were 0.57971 and
0.05429. Adding the experimental BFGS operations made the two results exactly
equal through the first 100 iterations; at the independently restarted
400-iteration limits the maxima were 1.43e-12 and 0 respectively, with
matching statuses. Case 339 remained unconverged. These two cases do not prove
that the arithmetic is generally equivalent or identify why full embeddings
end differently.

## Full embedding

Both local CPython 3.12 wheels were built from source
`4defcb251ace0d17b454fd02fe27eb7729bef842` with the same debug settings; the
candidate additionally applies `experimental.patch.gz`. macOS 27.0.1 arm64,
CPython 3.12.13, Rust 1.100.0, NumPy 2.3.5 and the RDKit 2026.09.3 wheel
were used. Wheel SHA-256 values:

- source baseline: `15fc88ad0ed56686a1bba1101fb91c73cb94ac8b0ce4dd2c7b58bc8a9f24a60f`
- experimental candidate: `1714d7291af5b49fc252ac0e55d2bb47a735bf209ffbb66a273564d2367e6fa5`
- reference RDKit: `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`

All sets were previously exposed during development; none is an independent
holdout. For the original 492 reference-embeddable cases, the baseline and
candidate both agreed with RDKit on first-attempt success/failure in 492/492.
On the separate exposed 494-case follow-up, agreement changed from 492/494 to
494/494: the two changed cases were the macrocycles 8 and 339. Each arm
succeeded 337 times, and no input produced a harness error. This is not a
population estimate.

In default-limit runs on the original fixed 500-input sample, RDKit embedded
492 and all 492 embedded in both chematic builds. The unaligned-coordinate
match threshold was maximum component difference below 0.01 Å. Symmetry-aware
RMSD uses stereochemistry-preserving heavy-atom graph automorphisms and proper
rotation; none hit the 10,000-match limit.

| Measurement | Baseline | Candidate | Gained | Lost |
|---|---:|---:|---:|---:|
| Unaligned coordinate difference < 0.01 Å | 206 | 209 | 12 | 9 |
| Symmetry-aware heavy-atom RMSD < 0.01 Å | 331 | 327 | 12 | 16 |
| Symmetry-aware heavy-atom RMSD < 0.1 Å | 454 | 453 | 11 | 12 |

Symmetry-aware heavy-atom RMSD median/p95/max was
0.00301/0.24712/2.48262 Å for baseline and 0.00302/0.31931/2.31963 Å for
candidate. Both preserved all 198 specified atom/bond labels tested. For the
specific two macrocycles, default-limit symmetry-aware RMSDs were
1.14284 → 0.52694 Å and 1.48307 → 1.32772 Å; first-attempt success/failure
also changed to match the reference. This does not establish physical pose
quality or prove that the candidate is better generally: the small gain in
unaligned matches is accompanied by a worse p95 and fewer very close aligned
matches on this exposed sample. No production arithmetic change is proposed.

## Reproduce

Run `python3 benchmarks/2026-12-06-etkdg-fma-stereo/check.py` to check all
recorded field, first-attempt and paired quality results. Per-case inputs,
outputs and the experimental patch are archived here; prior shared 4D states
and the hash-checked, wheel-assisted ABI harness are in #1588. The private ABI
harness and Python callback must run in an isolated child process.

Build a baseline debug wheel from the source commit; in a separate disposable
checkout run `gzip -dc benchmarks/2026-12-06-etkdg-fma-stereo/experimental.patch.gz | git apply` and build the candidate with the same
`maturin build --locked` command and CPython interpreter. The candidate's
shared-state test can be rerun after decompressing the prior report's
`source-state.json.gz`:

```sh
MACRO4_STATE=/tmp/macro-source.json MACRO4_OUTPUT=/tmp/fused.json \
  cargo test -p chematic-3d --lib temporary_macro4_fullfield_iterations
```

For the field-only candidate, apply the same patch with `git apply
--include=crates/chematic-3d/src/rdkit_embed/dg.rs` and leave the BFGS file
unchanged. The compressed patch expands to SHA-256
`b42e1ecef138f42725f9ebf8a25958348274d12ebd4c5822f97c6102b4fc384e`.

Extract the two stored `*-sample.json.gz` files and run `first-attempt.py`
with each extracted wheel and the pinned RDKit/NumPy environment. For example,
`python first-attempt.py /tmp/original-sample.json chematic /tmp/result.json`.
Use `rdkit` instead of `chematic` for a fresh reference run. For the 500-input
coordinate and stereo comparison run
`python scripts/benchmarks/etkdg_wheel_quality_differential.py --sample 500
--output /tmp/quality.json` once per wheel. Run `macro-probe.py` once per
wheel to reproduce the two-case measurements. Wheel and extension hashes
should be recorded; independently built wheels need not have identical bytes.
