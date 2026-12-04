# Published Linux x86-64 wheel ETKDG comparison

On an Apple Silicon macOS host, Docker Desktop (server 28.3.2, Linux arm64) ran an **emulated Linux x86-64** container (`python:3.12-slim`, image digest `sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016`, Linux 6.10.14, glibc 2.41, CPython 3.12.16). This is not a native x86-64 host or a performance comparison. The published chematic 1.2.13, RDKit 2026.9.3 and NumPy 2.5.5 x86-64 wheels were downloaded from PyPI and their SHA-256 values matched PyPI's version-specific JSON metadata; [manifest](2026-12-04-etkdg-linux-x86/manifest.json) records the filenames, hashes and interpreter. Measurements ran with networking disabled, the repository mounted read-only and Rayon/OpenBLAS/OMP threads set to one.

The same 500 rows, selected from the pinned 10k SMILES corpus with `random.Random(7)`, and ETKDGv3 seed 42 were used in the [macOS wheel experiment](2026-12-04-etkdg-wheel-bounds.md). The eight exclusions and all 492 sampled indices were identical. Both Linux wheels generated a conformer for all 492. For all coordinates at corresponding atom indices to match, the largest absolute, **unaligned** coordinate difference must be below 0.01 Å.

| Measurement | Emulated Linux x86-64 published wheels | macOS arm64 published wheels |
|---|---:|---:|
| Successful conformers | 492/492 | 492/492 |
| Unaligned coordinate difference < 0.01 Å | 491/492 | 206/492 |
| Exactly equal unaligned coordinates | 489/492 | not reported |
| Largest unaligned difference | 0.015835 Å | 6.8967 Å |
| Fixed-index heavy-atom RMSD < 0.01 Å | 492/492 | 331/492 |
| Fixed-index heavy-atom RMSD median / p95 / max | <1e-14 / <1e-14 / 0.009334 Å | 0.0030 / 0.2648 / 2.9803 Å |

RMSD uses an optimal translation and proper rotation, without reflection or symmetry-related atom permutation. A separate symmetry-aware heavy-atom fit was also below 0.01 Å for all 492; no case reached its 10,000-mapping cap. Across 70 molecules with specified CIP labels, both Linux results preserved all 167 atom and 31 bond labels: no checked label was inverted or unassigned. This covers neither unspecified stereochemistry nor all stereo classes or chemical geometry validity. [Per-case quality data](2026-12-04-etkdg-linux-x86/quality.json) retain inputs, status, RMSDs and stereo outcomes. Six independent alignment/stereo harness tests passed in the container.

For both standard and macrocycle 1–4 bounds, with and without triangle smoothing, Linux matrices were exactly equal for all 492. The independently produced initial coordinates and complete plain distance-geometry coordinates (experimental torsions and basic knowledge disabled) were also exactly equal for all 492. The only ETKDG case over the 0.01 Å threshold was index 150, `[O-][N+](=O)C1=CC(=C(NN=CC2=CC=CC=C2)C=C1)[N+]([O-])=O`, with maximum unaligned difference 0.0158343 Å and fixed-index heavy-atom RMSD 0.0093336 Å. Its bounds, initial coordinates and plain-DG result were exactly equal. The other two non-identical ETKDG results differ by 0.0001068 Å and 0.0000580 Å. The plain-DG path does not reproduce this remaining difference. It uses different settings and independent runs, so these observations do not pinpoint the first divergence in full ETKDG or prove equivalence of intermediate attempts. [Per-case bounds data](2026-12-04-etkdg-linux-x86/bounds.json) include all four matrix configurations and both intermediate checks.

The Python patch version, wheel build, operating system and instruction translation all differ from the macOS run; this comparison alone does not identify the cause of the macOS gap. Native Linux x86-64 testing remains necessary.

## Reproduce

From the repository root, choose a writable directory as `ETKDG_WHEEL_WORK`, and use the same pinned image. Download `chematic==1.2.13`, `rdkit==2026.9.3` and `numpy==2.5.5` binary wheels inside an amd64 container to that directory. Run [`verify_wheels.py`](2026-12-04-etkdg-linux-x86/verify_wheels.py) in a network-enabled amd64 container with that directory mounted at `/work`; it checks each SHA-256 against PyPI and extracts the wheels to `/work/site`. Then run each benchmark without network access:

```sh
docker run --rm --network none --read-only --tmpfs /tmp --platform linux/amd64 \
  -e PYTHONPATH=/work/site -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e RAYON_NUM_THREADS=1 \
  --mount type=bind,src="$ETKDG_WHEEL_WORK",dst=/work \
  --mount type=bind,src="$PWD",dst=/repo,readonly \
  python@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016 \
  python /repo/scripts/benchmarks/etkdg_wheel_quality_differential.py --output /work/quality.json
```

Repeat with `etkdg_bounds_wheel_differential.py --output /work/bounds.json`. The measurement does not require network access after wheel verification.

## Experimental torsion follow-up

RDKit's public `GetExperimentalTorsions` reports a nonzero sixth Fourier coefficient for 197/492 molecules. The three molecules with any nonzero final coordinate difference all belong to that group; the other 194 in the group matched exactly, as did all 295 without a sixth coefficient. This is an observed association in one sample, not evidence that the sixth-order term causes the difference. All per-case torsions, coefficients and the original seed-42 deltas are retained in [torsion-stage.json](2026-12-04-etkdg-linux-x86/torsion-stage.json).

We also compared the three non-identical molecules (indices 78, 150 and 497) and one exactly matching molecule with a sixth-order term (index 5), selected after inspecting the sample. Each was embedded with seeds 1, 2, 7, 42 and 100 under three settings. With experimental torsions disabled, both plain DG and the basic-knowledge-only setting produced exactly matching coordinates for all 20 molecule/seed pairs. With experimental torsions and basic knowledge enabled, exact matches out of five seeds were 5 for index 5, 3 for 78, 1 for 150 and 2 for 497. The largest absolute unaligned differences in those groups were 0, 0.0001068, 0.015835 and 0.0000645 Å, respectively. All 60 runs completed. These are separate full embedding runs with different settings, so they do not show which internal operation first diverges or whether a given attempt is shared.

As a separate source-level check, the `c98d73f64` chematic source tree was run on macOS with the basic-knowledge terms disabled to list the ordered experimental torsion atom indices, signs and coefficients. Its lists matched the Linux RDKit wheel's public lists exactly, in order, for all 492 molecules. This compares source-derived parameters to the wheel's public output; it is not introspection of the chematic Linux wheel and does not compare the additional basic-knowledge terms, energies, gradients or minimization trajectories. [Source parameters](2026-12-04-etkdg-linux-x86/source-torsions.json) and the [comparison digest](2026-12-04-etkdg-linux-x86/torsion-comparison.json) preserve the check.

To repeat the wheel census and 60 probes, run `scripts/benchmarks/etkdg_torsion_stage_differential.py --bounds /work/bounds.json --output /work/torsion-stage.json` in the container above. For the source check, run `cargo run -p chematic-3d --example etkdg_experimental_torsion_probe -- torsion-stage.json source-torsions.json`, then `python scripts/benchmarks/compare_etkdg_torsion_preferences.py --rdkit-stage torsion-stage.json --source source-torsions.json --output comparison.json`.

### Torsion energy and gradient at shared initial coordinates

As a narrower diagnostic, the Linux x86-64 RDKit 2026.09.3 wheel's private `CrystalFF::TorsionAngleContribs` was evaluated at the plain-DG coordinates of the four selected molecules and five seeds above. The chematic source's `Etk3dField` evaluated the **same serialized coordinates and torsion parameters** on macOS arm64 in a debug build. All 20 aggregate energies and gradients, and all 50 individual term energies and gradients, were numerically identical (maximum absolute difference zero). The input coordinates, parameters and both outputs are retained in [wheel results](2026-12-04-etkdg-linux-x86/torsion-wheel-energy-grad.json) and [source results](2026-12-04-etkdg-linux-x86/torsion-source-energy-grad.json).

This probe uses undocumented C++ object layouts and symbols, not a supported RDKit API: it is pinned to the recorded library SHA-256, checks its layout and runs an independent finite-difference preflight, but is still a fragile diagnostic. It uses a fabricated owner and Python-owned vectors and must run only in a disposable, isolated container. It does not establish the chematic **wheel's** internal values, cover all configurations, inspect the additional basic-knowledge terms, or compare trajectories during minimization. The two sides were compiled for different architectures, so it also cannot isolate x86-specific behavior. In particular, equality at the initial coordinates does not rule out divergence at later coordinates or in the optimizer.

To reproduce, mount this repository read-only in the pinned container as `/repo`, with the verified wheel site and writable output directory at `/work` as above, and run `python /repo/scripts/benchmarks/etkdg_rdkit_wheel_torsion_probe.py /repo/benchmarks/2026-12-04-etkdg-linux-x86/torsion-stage.json /work/torsion-wheel.json`. On the macOS source checkout, run `ETK_TORSION_INPUT=/absolute/path/torsion-wheel.json ETK_TORSION_OUTPUT=/absolute/path/torsion-source.json cargo test -p chematic-3d --lib wheel_torsion_probe::compare_wheel_torsion_energy_grad -- --ignored`, then `python scripts/benchmarks/compare_etkdg_torsion_energy_grad.py /absolute/path/torsion-wheel.json /absolute/path/torsion-source.json`. The ignored test is a diagnostic entry point and does not change the release API.

### Torsion-only minimization and negative energies

Using the same four molecules, five seeds, initial coordinates and experimental torsion terms, we separately minimized a field containing **only** those torsions with the Linux RDKit wheel and a macOS arm64 debug source build. Each run started from the same plain-DG coordinates; we independently limited it to 1, 2, 4, 8–16 or 32 BFGS iterations with `forceTol=0.001`. These 260 runs are diagnostic restarts at different limits, not snapshots from a full ETKDG run. The original source at `2729a8986` and the wheel had numerically identical coordinates in 258/260 rows and the same status in 259/260. The only status mismatch was corpus index 150, seed 7, at 15 iterations: RDKit reported convergence, the source reported the iteration limit, and their coordinates remained equal. At 16 and 32 iterations the maximum coordinate difference was 0.0004355997 Å; both reported convergence.

Evaluating the wheel torsion field at the common 15-iteration coordinates gives energy -16.0082363241, gradient scale 0.1 and convergence-test numerator 0.0015598770. RDKit 2026.09.3 divides by `max(abs(energy) * scale, 1)`, giving 0.0009744215, below the 0.001 tolerance; the baseline divides by `max(energy * scale, 1)`, giving 0.0015598770. Replacing only the source `rdkit_bfgs.rs` file with the version at PR #1500 commit `555515434` produced identical numerical coordinates and statuses on all 260 rows. This diagnoses this deliberately isolated example and supports that fix; it does **not** prove that the full ETKDG difference for index 150 or the macOS wheel mismatch is caused by this convergence condition. Selection of these four molecules followed inspection of the original sample, and the wheel/source comparison crosses architecture and build settings.

Raw [wheel](2026-12-04-etkdg-linux-x86/torsion-minimize-wheel.json), [baseline source](2026-12-04-etkdg-linux-x86/torsion-minimize-baseline.json) and [PR #1500 source](2026-12-04-etkdg-linux-x86/torsion-minimize-fixed.json) coordinates and statuses are retained. The wheel probe additionally fabricates private `ForceField`, `Point3D` and shared-pointer layouts, verifies exact library hashes and deliberately skips destructors; its distance matrices leak until process exit. Like the energy/gradient probe, it must run in a disposable container and is not a supported RDKit API or an inspection of chematic's wheel.

To reproduce the Linux part in the pinned isolated container, mount the repository as `/repo` and use `python /repo/scripts/benchmarks/etkdg_rdkit_wheel_torsion_minimize.py /repo/benchmarks/2026-12-04-etkdg-linux-x86/torsion-stage.json /work/torsion-minimize-wheel.json`. For each source variant on macOS, use `ETK_TORSION_INPUT=/absolute/path/torsion-wheel.json ETK_TORSION_OUTPUT=/absolute/path/source-minimize.json cargo test -p chematic-3d --lib wheel_torsion_probe::compare_wheel_torsion_minimize -- --ignored`, where `torsion-wheel.json` is the energy-probe output described above. The candidate run used the PR #1500 BFGS file in an otherwise identical copy of the source tree. Compare outputs with `python scripts/benchmarks/compare_etkdg_torsion_minimize.py /absolute/path/torsion-minimize-wheel.json /absolute/path/source-minimize.json`.

### Pending candidate-wheel comparison

The #1500 commit `555515434ffdb136448ee791cab266801221adbe` was submitted to [the candidate-wheel build](https://github.com/kent-tokyo/chematic/actions/runs/47350583658); both jobs were queued when this note was written. No candidate Linux wheel or candidate result has yet been verified here. Once an artifact is available, verify its recorded source commit and wheel hash, extract it separately and rerun `etkdg_wheel_quality_differential.py` using the same pinned RDKit wheel and container. Compare the new output with the published-wheel [quality record](2026-12-04-etkdg-linux-x86/quality.json):

```sh
python scripts/benchmarks/compare_etkdg_quality_runs.py \
  benchmarks/2026-12-04-etkdg-linux-x86/quality.json /path/to/candidate-quality.json
```

The comparison checks the reference version, host and Python metadata, sample indices, exclusions, molecules and reference stereo before reporting successes, errors, fixed and symmetry-aware RMSD, unaligned thresholds and stereo labels. Threshold counts refer to cases successful in both runs; errors remain explicit. It does not verify wheel hashes by itself, so package provenance must be checked separately.
