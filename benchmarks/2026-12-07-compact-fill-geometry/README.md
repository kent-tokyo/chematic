# Compact fill: exposed PDB quality, stereo and time screen

This measures the release-profile source build of PR #1687 (`a11889f3`), not a released chematic package. It uses two previously exposed datasets: the 19 scaffold-screened PDB ligands from #1661 and the ten declared E/Z ligands from #1672. The 19-molecule historical exposure index is incomplete and the ten E/Z ligands are drawn from the existing 300-ligand development set. Neither dataset is an unused holdout, and the 0.5 Å fill threshold was selected after inspecting exposed data.

For each molecule and each seed (42 and 43), three arms requested 50 ETKDGv3 candidates, minimized with MMFF94 for at most 500 iterations and returned at most ten: RDKit post-minimization selection at 1.0 Å; source-built ordinary compact at 1.0 Å; and source-built compact with a 1.0 Å primary threshold plus a 0.5 Å fill. The primary and filled arms run independently from the same seed; every returned primary coordinate, energy, status and candidate index was checked to match the filled prefix exactly. All 58 molecule/seed rows completed for all three arms. `input-audit.json` checks indexed atomic numbers, charges, bond endpoints/types, isotope exclusion and heavy-atom prefix. The 19 inputs contain 19 declared atom centers across 14 molecules and no declared E/Z bonds; the other ten contain ten declared E/Z bonds and five declared atom centers across three molecules.

| Dataset and seed | Molecules with a returned pose ≤1 Å: RDKit / primary / fill | Returned conformers: primary / fill | Supplemental |
| --- | ---: | ---: | ---: |
| Scaffold 19, 42 | 12 / 13 / 13 | 143 / 167 | 24 |
| Scaffold 19, 43 | 12 / 13 / 14 | 147 / 165 | 18 |
| E/Z 10, 42 | 6 / 5 / 7 | 65 / 84 | 19 |
| E/Z 10, 43 | 7 / 6 / 7 | 66 / 85 | 19 |

The scores are symmetry-aware heavy-atom RMSDs to the deposited crystal pose. Finding a pose does not show that it can be selected without that reference. Conformers from one molecule and the two seed runs are correlated. All returned conformers had optimizer status zero, which alone does not establish a valid minimum. The filled arms returned 501 conformers in total, including 80 supplements. Under the checks below, none showed a declared-stereo contradiction, unevaluable declared stereo, or close heavy-atom contact.

The stereo screen is RDKit-based for all arms and tests only declared atom and double-bond stereo. It does not verify unspecified, enhanced or axial stereo. The contact screen flags heavy-atom pairs at least four graph bonds apart if their distance is less than 0.6 times the sum of RDKit van der Waals radii. Hydrogen contacts, near-graph pairs, bond lengths, angles, ring strain and physical stability are not comprehensively assessed. Zero flags in these small exposed sets does not establish general safety or conformer quality.

| Dataset and seed | Median seconds: RDKit / primary / fill | p95 seconds: RDKit / primary / fill |
| --- | ---: | ---: |
| Scaffold 19, 42 | 0.610 / 0.430 / 0.430 | 5.070 / 4.001 / 3.998 |
| Scaffold 19, 43 | 0.625 / 0.444 / 0.444 | 5.110 / 3.985 / 3.981 |
| E/Z 10, 42 | 0.888 / 0.629 / 0.628 | 1.283 / 0.937 / 0.940 |
| E/Z 10, 43 | 0.891 / 0.635 / 0.637 | 1.316 / 0.954 / 0.954 |

Timing used macOS 27.0.1 arm64, CPython 3.13.6 and one thread. Libraries and each API were warmed on ethanol. The three arm orders rotate by molecule/seed; each arm ran once per row, with parsing and crystal scoring outside the measured region. Timing boundaries include API output construction but differ between RDKit and chematic. Background load was not controlled; a short local verifier test ran during the first scaffold rows. p95 is nearest rank and therefore the maximum on each of these small samples. These numbers are exploratory, not a precise overhead estimate or an equal-deadline comparison, and exclude downstream costs of extra output.

The candidate wheel was built with `maturin build --release --locked` and rustc 1.100.0. Its SHA-256 is `57a1608c63b90b50e8297f7c027bf107de68408341259df534229eb6ce988017`; the RDKit 2026.09.3 published wheel SHA-256 is `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`. Loaded native binaries were checked byte-for-byte against these wheels. Input, probe, verifier and extension hashes are recorded in the raw JSONL metadata. The gzip SHA-256 values are `f576809f3e2f5989500130f6ee2f9107bfa7db6b6f55c37258d9462d8116c743` for scaffold19 and `b59f0f81cc1f15587f3397a61a0ecb780d0f65f7f14aacef3b2e1672421abdae` for E/Z10. Raw files retain every returned coordinate and screen result.

The summary script checks all molecule/seed rows, input and verifier hashes, primary-prefix equality, and recalculates every stored crystal RMSD and stereo/contact screen from coordinates. The input audit and its focused tests verify the graph-index and contact-screen assumptions.

```sh
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/validation/compact_fill_geometry_probe.py \
  benchmarks/2026-12-07-compact-fill-geometry/inputs/scaffold19.sdf.gz --output /tmp/scaffold19.jsonl
python scripts/validation/summarize_compact_fill_geometry.py \
  benchmarks/2026-12-07-compact-fill-geometry/inputs/scaffold19.sdf.gz /tmp/scaffold19.jsonl
```

Use `inputs/ez10.sdf.gz` for the E/Z dataset and a separate output path. Install the candidate source-built wheel and RDKit 2026.09.3 before running.
