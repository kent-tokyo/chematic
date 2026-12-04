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
