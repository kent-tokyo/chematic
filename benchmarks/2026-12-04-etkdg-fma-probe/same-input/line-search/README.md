# Line-search trial coordinates with identical distance-field input

On macOS arm64, the 245 shared bounds and initial-coordinate inputs from the [parent experiment](../README.md) were minimized with RDKit 2026.09.3's published wheel and a macOS debug build of chematic. This diagnostic contains only the three-dimensional distance-violation field, with no chirality, fourth dimension or ETKDG torsion terms. Each row is an independent minimization from the same initial position with `forceTol=0.001` and a limit of one or two BFGS iterations. The source uses the negative-energy fix from #1500 and fuses both distance and distance-energy accumulation, which matched the wheel's initial energy and gradient on these 245 inputs. We compare it with a second source build that additionally uses `lambda.mul_add(direction, old_position)` to compute each line-search trial coordinate.

| Iteration limit | Distance-field FMA only: exact coordinates | Also fuse trial coordinate: exact coordinates | Status mismatches |
|---|---:|---:|---:|
| 1 | 204/245 | 245/245 | 0 |
| 2 | 3/245 | 8/245 | 0 |

[Per-case maximum differences and statuses](paired-results.json) show 490 comparisons. Equal here means numerical equality of each serialized coordinate, not a cross-platform guarantee. These are selected cases without specified chiral centers, not an independent quality set; separately restarted minimizations do not show the complete ETKDG path.

For input index 32, the [wheel trace](wheel-trace.json) and [source trace](source-trace.json) both evaluate the same initial energy and gradient and the same first trial energy. Their next trial positions differ by 2.22e-16 Å, after the first trial is rejected. The [fused trial-coordinate trace](source-trace-fused.json) matches all five wheel evaluations numerically for that one-iteration run. This identifies a local rounding difference under these specific arithmetic settings; it does not rule out other rounding differences in the line search or later BFGS iterations. It is not evidence of an improved final geometry.

The wheel harnesses use private C++ object and vtable layouts, synthetic `Point` callbacks and Python-owned storage; destructors are intentionally skipped and distance matrices leak until process exit. They check the three library SHA-256 values and initial energies, but are fragile wheel-specific research tools, not supported APIs. Run each only as an isolated process on the pinned wheel. No wheel internals are changed.

To reproduce, generate `initial.jsonl` using the parent instructions, retaining its SHA-256. In a disposable checkout of PR #1495 commit `8064f18d4`, replace `crates/chematic-ff/src/rdkit_bfgs.rs` with the file from #1500 commit `555515434`, then apply [source-diagnostic.patch](source-diagnostic.patch). The patch includes the two distance FMA changes and temporary Rust tests. With the pinned RDKit wheel and interpreter:

```sh
python wheel-minimize.py initial.jsonl wheel.json
DG_INPUT=/absolute/path/initial.jsonl DG_OUTPUT=/absolute/path/baseline.json \
  cargo test -p chematic-3d --lib temporary_minimize_shared_coordinates
# Apply point-fused.patch to the PR #1500 BFGS file, then rerun:
DG_INPUT=/absolute/path/initial.jsonl DG_OUTPUT=/absolute/path/fused.json \
  cargo test -p chematic-3d --lib temporary_minimize_shared_coordinates
python compare.py wheel.json baseline.json fused.json paired.json
```

`wheel-trace.py` and `temporary_trace_shared_coordinates` repeat the trace for index 32; run the Rust trace test before and after applying `point-fused.patch`. The report records an exploratory patch, not a production change.

## Full ETKDGv3 exploratory wheel comparison

We built a CPython 3.12 macOS arm64 release wheel from #1495 commit `8064f18d4`, replacing its BFGS file with #1500's `555515434` version and applying both `combined.patch` from the parent report and `point-fused.patch` above. The resulting local wheel SHA-256 is `710660d5598095bfdee654de0c4dee403373df1c2080766e02b7124d9fc6caed`. The previously built negative-energy-fix baseline and distance-only combined candidate have SHA-256 values `788ebe2b00b1939d22db21275fc77a3cec4293df476c6a6b4f70e14a323d8cc0` and `3d24a7f0e6d748d8e57b38acbb05c71f871568dab9b009a9c32d41798abd6064`. The reference is the published RDKit 2026.9.3 wheel described in the parent report. These are source candidate wheels, not published chematic packages.

On the same fixed 500-input sample with seed 42, RDKit embedded 492 molecules. All three candidate wheels embedded all 492. The baseline and distance-only combined candidate each matched 206/492 within 0.01 Å maximum unaligned coordinate difference; adding fused trial positions matched 202/492. Compared with the distance-only candidate, five previously unmatched cases matched and nine previously matched cases no longer did. [Full per-case results](full-etkdg.json) retain errors, inputs and absolute differences. A lower coordinate-match count does not establish worse physical geometry, and this single run does not identify every other arithmetic difference. We did not adopt the exploratory change.

The run used the per-case `bench_etkdg_seed_parity.py` from #1494 commit `e489fbe4245d4c7bdcf794c207291ea13669a252`, RDKit and NumPy 2.5.5 on macOS 27.0.1 arm64, CPython 3.12.13 and one thread. Reproduce with separately extracted wheel sites using the parent report's aggregate command, adding `--arm trial_fused=/path/to/candidate-site` and the #1494 script to retain per-case output.

The [second-iteration follow-up](second-step/README.md) tests additional BFGS rounding choices with the same inputs. These are separate experiments and are not production changes.
