# Checked ETKDGv4 optimization from shared initial coordinates

The experimental checked optimizer adds basic-knowledge, tetrahedral and
assigned-stereo, clash, double-bond geometry and sp2-linearity checks to the
energy-gated optimizer. It returns the first rejection for each attempt and
retries from the last coordinates, up to the supplied limit. Reaching the limit
returns the last rejection. It accepts a single explicit-hydrogen fragment and
starts a chiral molecule's fourth coordinate at zero. This is not yet the full
initial-coordinate generation or complete ETKDGv4 embedding API.

## Fixed-corpus sample

On macOS arm64, CPython 3.12.13 and the RDKit 2026.09.3 wheel, select zero-based
indices `0, 307, ..., 9517` from the fixed 10,000-SMILES corpus. Skip inputs over
90 explicit-hydrogen atoms. For each remaining molecule, RDKit first generates
seed-42 ETKDGv4 initial coordinates; both tools then optimize *those same 3D
coordinates* with the wheel's ETKDGv4 settings and at most five attempts. The
Rust path uses RDKit-compatible base gradients and enables small-ring torsions.
RDKit's checks and chematic's checked path were implemented independently;
agreement here is evidence for these cases, not proof of general equivalence.

| Result | Count |
| --- | ---: |
| Selected | 32 |
| Skipped, over 90 atoms | 2 |
| Evaluated | 30 |
| Both accepted | 29 |
| Both rejected | 1 |
| Different acceptance result | 0 |
| Both accepted and every raw coordinate differs by < 0.01 Å | 15 / 29 |

For the 29 accepted pairs, atom-by-atom RMSD without alignment or symmetry
mapping had median 0.00258 Å and maximum 1.53490 Å. The largest difference is
corpus index 3377: both tools accepted, but chematic required three attempts
and the wheel reported one failed attempt. The bounds matrices for this input
and index 307 differ from the wheel by at most 1.78e-15 Å. This rules out a
large initial bounds discrepancy for those two inputs; it does not identify
the later divergence. The two atom-order checks compare atomic numbers, not a
full graph-isomorphism proof.

The sample is small and selected deterministically, not randomly. It does not
measure initial embedding success, speed, symmetry-aligned RMSD, stereochemical
inversion rate, Linux wheel behavior, or general conformer quality. In
particular, matching acceptance here does not imply the same final structure.
Synthetic tests separately check rejection of a reflected specified chiral
center, an inverted specified double bond, a clash and a linear sp2 geometry.

Reproduction with the pinned wheel installed:

```sh
python benchmarks/2026-12-06-etkdg-v4-checked-optimization/wheel-oracle.py /tmp/wheel.json
CHEMATIC_AIO_REPORT=/tmp/report.json cargo test -p chematic-3d --lib compare_checked_optimization_on_fixed_corpus_sample -- --ignored --nocapture
```

The checked-in fixture and report are platform-specific; the ignored numerical
comparison test is restricted to macOS arm64. SHA-256 values:

- Corpus: `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`
- Oracle: `8138f926b399a31dd5d946c48007188cd6191926077d2be42dfe05a9ea4e61dc`
- Wheel fixture: `6fc75549007706856815c17658e4ef11737735675143edaacb647f383c9b5173`
- Rust report: `83b9e8fa148337b29c35de74b93e94b8d3ffc8d7e5ac853a373b8f9292847258`
